"""Native molecular, fixed-pivot and asymmetric-kernel acceptance checks."""
import bootstrap_r12
import json,time,tempfile,sys
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
from numba import set_num_threads
from energy_r28 import gradient as base_gradient,scf as base_scf
from energy_r312 import gradient,scf,specification
from contract_r30 import validate_gradient,parse
from basis_r7 import basis,Z
from resources_r7 import Resources
from eri_kernel_r19 import records
from eri_control_r20 import evaluate as base_evaluate,pair_bounds
from eri_control_r312 import evaluate
from oracle_r30 import Oracle as BaseOracle
from oracle_r312 import Oracle
out=Path(sys.argv[1]);data=[]
def log(**v):
 data.append(v);out.write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(v),flush=True)
set_num_threads(2)
with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
 r=Resources(1500,td,128)
 # Native molecular check of a common tight pivot sequence, including diffuse/polarization functions.
 els=('O','H','H');x=np.array([[0.,0.,0.],[.9572,0.,0.],[-.239,.927,0.]])/0.529177210903
 kw=dict(name='6-31+g(d,p)-6d',method='hf',res=r,chol_tol=1e-11)
 a=base_scf(els,x,**kw);piv=a['eri_meta']['pivots'];kw.update(chol_tol=1e-8,fixed_pivots=piv)
 a,g0=base_gradient(els,x,**kw);b,g=gradient(els,x,**kw)
 de=abs(a['E']-b['E']);dg=float(np.max(abs(g-g0)));assert a['eri_meta']['pivots']==b['eri_meta']['pivots']==piv;assert de<1e-8 and dg<1e-7
 validate_gradient(b,g,x.shape,10,specification('hf'));log(test='fixed_pivot_native',E=b['E'],rank=len(piv),delta_E=de,delta_gradient=dg,residual=b['eri_meta']['max_residual'],gradient=g.tolist())
 v=np.random.default_rng(312).normal(size=x.shape);v-=v.mean(0);v/=np.linalg.norm(v);analytic=float(np.sum(v*g))
 for h in [1e-3,5e-4]:
  m=scf(els,x-h*v,**kw);p=scf(els,x+h*v,**kw);assert m['eri_meta']['pivots']==p['eri_meta']['pivots']==piv
  err=abs((p['E']-m['E'])/(2*h)-analytic);log(test='fd_fixed_pivot',h=h,error=err,max_residual=max(m['eri_meta']['max_residual'],p['eri_meta']['max_residual']));assert err<1e-6
 # Same SCF/gradient dispatch in hybrid DFT and open-shell HF.
 for e,y,opts in [(els,x,dict(name='sto-3g',method='pbe0',grid=(50,29,1))), (('O','H'),x[:2],dict(name='sto-3g',method='hf',mult=2))]:
  a,g0=base_gradient(e,y,res=r,**opts);b,g=gradient(e,y,res=r,**opts);ne=sum(Z[z] for z in e);validate_gradient(b,g,y.shape,ne,specification(opts['method']));de=abs(a['E']-b['E']);dg=float(np.max(abs(g-g0)));log(test='native_dispatch',elements=e,method=opts['method'],E=b['E'],delta_E=de,delta_gradient=dg);assert de<1e-8 and dg<1e-7
 # Actual asymmetric SN2 candidate, not a symmetric model. Six columns, synthetic adjoints.
 inp=Path(sys.argv[2]);d=parse(inp);e=tuple(d['elements']);y=np.asarray(d['geometry']);bas=basis(e,d['basis']);i,j=np.tril_indices(len(bas[0]));ij=np.column_stack((i,j));rec=records(y,bas,ij,r);piv=np.array([0,7,len(i)//4,len(i)//2,3*len(i)//4,len(i)-1]);U=np.random.default_rng(313).normal(size=(len(piv),len(i)))*1e-4
 fs=[lambda:base_evaluate(len(y),bas[0],ij,piv,U,rec),lambda:evaluate(len(y),bas[0],ij,piv,U,rec)];a,_=fs[0]();candidate,_=fs[1]();dg=float(np.max(abs(a-candidate)));assert dg<1e-10
 times=[[],[]]
 for k in range(3):
  for j in ([0,1] if k%2==0 else [1,0]):
   t=time.perf_counter();fs[j]();times[j].append(time.perf_counter()-t)
 log(test='asymmetric_sn2_chunk',entries=U.size,gradient_error=dg,seconds=times,medians=[float(np.median(t)) for t in times])
 # Fixed lane reduction and the existing screening bound remain valid.
 set_num_threads(1);single,_=fs[1]();set_num_threads(2);delta=float(np.max(abs(single-candidate)));log(test='thread_determinism',error=delta);assert delta<1e-12
 bounds=pair_bounds(*rec);screened,stats=evaluate(len(y),bas[0],ij,piv,U,rec,bounds,1e-8);err=float(np.max(abs(screened-candidate)));log(test='existing_screen_contract',error=err,bound=stats['bound'],skipped=stats['skipped']);assert stats['bound']<=1e-8 and err<=stats['bound']+1e-12
 # Candidate/legacy cannot reuse the same checkpoint protocol.
 keys=('charge','mult','method','ax','omega','unrestricted','dielectric','surface_n','surface_scheme','surface_width','surface_gamma','nonpolar','radii','chol_tol','solver','maxiter','scf_mode','grid_cache','stability_check','adjoint_mode','derivative_budget','fixed_pivots','dispersion','dispersion_s6','dispersion_atm')
 cfg={k:d[k] for k in keys};cfg.update(name=d['basis'],grid=tuple(d['grid']),res=r);root=Path(td)/'identity';root.mkdir();a=BaseOracle(e,cfg,root,10,None);b=Oracle(e,cfg,root,10,None);assert a.pid!=b.pid and a.key(y)!=b.key(y);log(test='checkpoint_identity',base=a.pid,candidate=b.pid,different=True)
