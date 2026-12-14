"""Molecular contracted ERI checks versus historical direct Hermite sums and finite differences."""
import sys,os,json,time
from pathlib import Path
sys.path.insert(0,str(Path(os.environ['ADTS_SOURCE'])/'R12'))
import bootstrap_r12
import numpy as np
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from basis_r7 import basis
from gaussian_r5 import coeffs,coulomb
from eri_kernel_r19 import records,primitive
from range_eri_r25 import primitive_lr

def contract(k,l,rec,omega,deriv=True):
    off,p,cent,degree,c,w=rec;E=0.;g=np.zeros((3,3))
    for u in range(off[k],off[k+1]):
        for v in range(off[l],off[l+1]):
            ee,gg=primitive_lr(p[u],cent[u],degree[k],c[u],p[v],cent[v],degree[l],c[v],deriv,omega);z=w[u]*w[v];E+=z*ee;g+=z*gg
    return E,g

def reference(k,l,x,b,ij,omega):
    A,L,ex,co,ns=b;i,j=ij[k];a,d=ij[l];E=0.
    for ii in range(ns[i]):
        for jj in range(ns[j]):
            p=ex[i,ii]+ex[j,jj];P=(ex[i,ii]*x[A[i]]+ex[j,jj]*x[A[j]])/p;I,w=coeffs(ex[i,ii],ex[j,jj],L[i],L[j],x[A[i]],x[A[j]])
            for aa in range(ns[a]):
                for dd in range(ns[d]):
                    q=ex[a,aa]+ex[d,dd];Q=(ex[a,aa]*x[A[a]]+ex[d,dd]*x[A[d]])/q;J,z=coeffs(ex[a,aa],ex[d,dd],L[a],L[d],x[A[a]],x[A[d]])
                    E+=co[i,ii]*co[j,jj]*co[a,aa]*co[d,dd]*coulomb(p,P,I,w,q,Q,J,z,omega)
    return E

def run():
    set_num_threads(2);rng=np.random.default_rng(88);results=[]
    with threadpool_limits(limits=2):
        for els,x,name in [(('O','H','H'),np.array([[0.,0.,0.],[1.43,0,1.1],[-1.43,0,1.1]]),'sto-3g'),(('O','H'),np.array([[0.,0.,0.],[0.,0.,1.85]]),'6-31+g(d,p)-6d')]:
            start=time.perf_counter();b=basis(els,name);n=len(b[0]);ij=np.column_stack(np.tril_indices(n));rec=records(x,b,ij);N=len(ij)
            pairs=[(int(k),int(l)) for k,l in rng.integers(0,N,size=(24,2))]+[(0,0),(N-1,0),(N-1,N-1)]
            # force inclusion of a d-containing AO pair and inter-centre pair in diffuse case
            if np.max(b[1].sum(1))==2:
                d=np.flatnonzero(b[1].sum(1)==2)[0];k=np.flatnonzero((ij[:,0]==d)&(ij[:,1]==0))[0];pairs.append((int(k),N-1))
            v=rng.normal(size=x.shape);v-=v.mean(0);v/=np.linalg.norm(v);h=2e-4;rp=records(x+h*v,b,ij);rm=records(x-h*v,b,ij)
            err=0.;der=0.;sym=0.;zero=0.;limit=0.
            for k,l in pairs:
                for omega in (.15,.25,.8):
                    ee,g=contract(k,l,rec,omega);ref=reference(k,l,x,b,ij,omega);err=max(err,abs(ee-ref));sym=max(sym,abs(ee-contract(l,k,rec,omega,False)[0]));ids=[b[0][z] for z in (*ij[k],*ij[l])];G=np.zeros_like(x)
                    for a,gg in zip(ids,[*g,-g.sum(0)]):G[a]+=gg
                    fd=(contract(k,l,rp,omega,False)[0]-contract(k,l,rm,omega,False)[0])/(2*h);der=max(der,abs(fd-np.sum(G*v)))
                zero=max(zero,abs(contract(k,l,rec,0.,False)[0]));limit=max(limit,abs(contract(k,l,rec,1e6,False)[0]-reference(k,l,x,b,ij,-1.)))
            psd=None
            if n<=7:
                M=np.array([[contract(k,l,rec,.25,False)[0] for l in range(N)] for k in range(N)]);full=np.array([[reference(k,l,x,b,ij,-1.) for l in range(N)] for k in range(N)]);psd=[float(np.linalg.eigvalsh((a+a.T)*.5)[0]) for a in (M,full-M)]
            r=dict(elements=els,geometry_bohr=x.tolist(),basis=name,AOs=n,quartets=len(pairs),omega=[.15,.25,.8],max_reference_error_Eh=err,max_directional_derivative_error=der,max_pair_symmetry_error=sym,zero_limit_error=zero,large_omega_error=limit,minimum_eigenvalues_LR_SR=psd,seconds=time.perf_counter()-start,passed=err<1e-10 and der<1e-6 and sym<1e-10 and zero<1e-14 and limit<1e-8 and (psd is None or min(psd)>-1e-10))
            results.append(r);Path(os.environ['ADTS_RANGE_RESULTS']).write_text(json.dumps(results,indent=2)+'\n');print(r,flush=True)
if __name__=='__main__':run()
