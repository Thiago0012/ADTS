"""Compact SCF gradient: fixed-pivot Cholesky adjoint; blocked XC and continuum.
Analytic for s/p/d; finite differences remain separate. Not SMD.
"""
import numpy as np
from numba import njit,get_num_threads
from gradient_integrals_r5 import one_derivative
from adjoint_r12 import emit
from adjoint_r20 import controlled_adjoint
from eri_control_r20 import pair_bounds,evaluate
from eri_kernel_r19 import two_body as fused_two_body, record_bytes
import tempfile, pathlib
from engine_r28 import scf
from basis_r7 import basis,Z
from resources_r7 import Resources
@njit(cache=False)
def onebody(x,z,A,L,ex,co,ns,P,W):
    D=P.sum(axis=0);G=np.zeros_like(x)
    for i in range(len(A)):
        for j in range(i+1):
            f=1 if i==j else 2
            for a in range(ns[i]):
                for b in range(ns[j]):
                    weight=f*co[i,a]*co[j,b]
                    for which in range(2):
                        atom=A[i] if which==0 else A[j]
                        for k in range(3):
                            s,t,v=one_derivative(ex[i,a],ex[j,b],L[i],L[j],x[A[i]],x[A[j]],x,z,which,k)
                            G[atom,k]+=weight*(D[i,j]*(t+np.sum(v))-W[i,j]*s)
                            for c in range(len(x)):G[c,k]-=weight*D[i,j]*v[c]
    for a in range(len(x)):
        for b in range(a):
            d=x[a]-x[b];v=-z[a]*z[b]*d/np.linalg.norm(d)**3;G[a]+=v;G[b]-=v
    return G
def gradient_tile(block,threads):
    return min(max(1,block),max(16,2*threads))

def gradient(els,x,charge=0,mult=1,name='sto-3g',method='pbe0',on_scf=None,**kw):
    if method not in ('hf','pbe','pbe0'):raise ValueError('R9 gradient supports HF/PBE/PBE0')
    if kw.get('ghost') is not None:raise ValueError('Ghost gradients not supported')
    b=basis(tuple(els),name);x=np.asarray(x,float).reshape(-1,3);z=np.array([Z[e] for e in els],float)
    if np.max(b[1].sum(1))>2:raise ValueError('s/p/d gradient domain')
    res=kw.get('res') or Resources();kw['res']=res
    backend=kw.get('eri_backend','r30')
    if backend=='r312':
        from eri_control_r312 import evaluate as evaluate_eri
    elif backend=='r30':evaluate_eri=evaluate
    else:raise ValueError('Unknown internal ERI backend')
    out,d=scf(els,x,charge,mult,name,method,details=True,**kw)
    try:
        if on_scf is not None:on_scf(out,d['P'])
        W=sum((C[:,:n]*e[:n])@C[:,:n].T for C,e,n in zip(d['C'],d['eps'],(out['na'],out['nb'])))
        f=d['g'];N=len(f.ij);rank=len(f.pivots);tile=gradient_tile(res.block,get_num_threads());chunk=tile;nb=len(b[0]);
        # Work arrays only: L and U backed by disk. Conservative local bound;
        # OS page cache, BLAS, JIT and other processes are not a hard RSS guarantee.
        record_memory=record_bytes(b,f.ij)
        work=record_memory+8*(4*tile*N+4*chunk*N+60*nb*nb+rank*x.size+128*tile*(x.size+8)+N*10)
        while work>res.limit and tile>min(16,res.block):
            tile=max(min(16,res.block),tile//2);chunk=tile;work=record_memory+8*(8*tile*N+60*nb*nb+rank*x.size+128*tile*(x.size+8)+N*10)
        res.check(work,'Blocked Cholesky gradient work arrays');res.disk(8*rank*N)
        emit(res,'GRADIENT_PLAN',adjoint_disk_bytes=8*rank*N,work_bytes=work,rank=rank,pairs=N,tile=tile,chunk=chunk,threads=get_num_threads())
        if kw.get('fast',False):raise ValueError('Fast derivative prototype not released')
        emit(res,'GRADIENT_ONE_BODY_BEGIN');G1=onebody(x,z,*b,d['P'],W);emit(res,'GRADIENT_ONE_BODY_COMPLETE')
        G2=np.zeros_like(x);Gxc=np.zeros_like(x);Gsol=np.zeros_like(x)
        budget=float(kw.get('derivative_budget',0.));bounds=pair_bounds(*f.records) if budget>0 else None;screen_bound=0.;screen_count=0;entry_count=0;max_lane_ratio=0.;exact_zero=0;structural_zero=0
        if not np.isfinite(budget) or budget<0:raise ValueError('Invalid derivative error budget')
        with tempfile.TemporaryDirectory(dir=res.scratch,prefix='adts_U_') as tmp:
            U=np.memmap(pathlib.Path(tmp)/'adjoints.bin',mode='w+',shape=(rank,N),dtype='float64')
            try:
                adjoint=controlled_adjoint(f,d['P'],1. if method=='hf' else kw.get('ax',.25) if method=='pbe0' else 0.,U,res,tile,kw.get('adjoint_mode','reverse'))
                U.flush();emit(res,'GRADIENT_TWO_BODY_BEGIN',rank=rank)
                for k in range(0,rank,chunk):
                    stop=min(k+chunk,rank)
                    gg,stats=evaluate_eri(len(x),b[0],f.ij,np.array(f.pivots[k:stop]),np.asarray(U[k:stop]),f.records,bounds,budget*(stop-k)/rank)
                    G2+=gg;screen_bound+=stats['bound'];screen_count+=stats['skipped'];entry_count+=stats['entries'];max_lane_ratio=max(max_lane_ratio,stats['estimated_lane_ratio']);exact_zero+=stats['zero_weights'];structural_zero+=stats['structural_zeros']
                    emit(res,'GRADIENT_TWO_BODY_PROGRESS',done=stop,total=rank)
            finally:U._mmap.close()
        if screen_bound>budget:raise RuntimeError('Derivative screening budget exceeded')
        out['eri_gradient_control']=dict(adjoint=adjoint,screen_budget_Eh_per_bohr=budget,screen_bound_Eh_per_bohr=screen_bound,screened_entries=screen_count,total_entries=entry_count,exact_zero_weights=exact_zero,structural_zeros=structural_zero,estimated_max_lane_ratio=max_lane_ratio,screen_scope='two-electron derivative only, exact-arithmetic bound; not total gradient error')
        emit(res,'ERI_GRADIENT_CONTROL',**out['eri_gradient_control'])
        f.records=None  # ERI records no longer needed; release before XC/continuum.
        emit(res,'GRADIENT_TWO_BODY_COMPLETE',rank=rank)
        if method!='hf':
            if kw.get("scf_mode","adaptive")=="legacy" and kw.get("grid",(45,14,28))[2]!=1:
                from grid_derivative_r9 import grid_gradient
            else:
                from grid_derivative_r18 import grid_gradient
            res.check(8*(res.block*(8*len(x)**2+60*len(b[0])+20*len(x))+60*nb*nb),'Blocked XC derivative')
            emit(res,'GRADIENT_XC_BEGIN')
            D=d['P'] if kw.get('unrestricted',False) else d['P'].sum(0)
            exc,g=grid_gradient(x,b,D,kw.get('grid',(45,14,28)),method,kw.get('omega',.3),kw.get('ax',.25),kw.get('unrestricted',False),block=res.block)
            if abs(exc-d['xc'].last)>1e-8:raise RuntimeError('Blocked XC mismatch')
            Gxc=g;emit(res,'GRADIENT_XC_COMPLETE')
        if d['field'] is not None:
            if kw.get('surface_scheme')=='sc02':
                from solv_sc02 import explicit_gradient
            else:from solvent_r16 import explicit_gradient
            emit(res,'GRADIENT_SOLVENT_BEGIN')
            gs,components=explicit_gradient(els,x,b,z,d['field'],d['P'].sum(0),kw.get('surface_n',74),return_components=True)
            Gsol=gs;out['solvent_gradient_components']={key:val.tolist() for key,val in components.items()}
            emit(res,'GRADIENT_SOLVENT_COMPLETE')
        G=G1+G2+Gxc+Gsol
        if not np.isfinite(G).all():raise RuntimeError('Nonfinite analytic gradient')
        parts=dict(one_body_Pulay_and_nuclear=G1,two_body=G2,xc=Gxc,solvent=Gsol)
        out['gradient_components']={k:v.tolist() for k,v in parts.items()}
        audit=dict(component_norms_Eh_per_bohr={k:float(np.linalg.norm(v)) for k,v in parts.items()},net_gradient_Eh_per_bohr=G.sum(0).tolist(),net_gradient_norm_Eh_per_bohr=float(np.linalg.norm(G.sum(0))),net_torque_Eh=np.cross(x-x.mean(0),G).sum(0).tolist(),cholesky_rank=rank,cholesky_residual=out['eri_meta']['max_residual'],cholesky_tolerance=out['eri_meta']['tolerance'],pivot_derivative='fixed_pivots; discrete pivot changes not differentiated')
        out['gradient_diagnostics']=audit;emit(res,'GRADIENT_DIAGNOSTICS',**audit)
        out['gradient_kind']='analytic_fixed_pivot_cholesky_with_Pulay_'+('r312' if backend=='r312' else 'r20');out['gradient_norm']=float(np.linalg.norm(G));return out,G
    finally:
        if d['field'] is not None:d['field'].close()
        d['g'].close()
