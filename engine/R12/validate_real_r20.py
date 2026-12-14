"""Real 17-atom geometry, minimal basis, no solvent: scope-limited full gradient regression."""
import bootstrap_r12
import numpy as np, tempfile,time,json,sys
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from resources_r7 import Resources
from input_r20 import read_xyz
from gradient_r19 import gradient as old
from gradient_r20 import gradient as new
from packed_eri_r20 import decompose
from basis_r7 import basis,Z
set_num_threads(4)
def log(**kw):print(json.dumps(kw),flush=True)
with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
 r=Resources(1600,td,128);els,x=read_xyz(sys.argv[1]);seed=np.load('../R18_validation/nearTS_HF_reference.npz');x=seed['x'];kw=dict(charge=-1,method='hf',name='sto-3g',res=r,chol_tol=1e-9)
 t=time.perf_counter();a,g=old(els,x,**kw);log(test='R19_real_full',E=a['E'],rank=a['eri_meta']['rank'],residual=a['eri_meta']['max_residual'],iterations=a['iterations'],gradient_norm=float(np.linalg.norm(g)),elapsed=time.perf_counter()-t)
 t=time.perf_counter();b,h=new(els,x,**kw,adjoint_mode='auto');err=float(np.max(abs(h-g)));log(test='R20_real_full',E=b['E'],rank=b['eri_meta']['rank'],residual=b['eri_meta']['max_residual'],iterations=b['iterations'],gradient_norm=float(np.linalg.norm(h)),energy_error=abs(b['E']-a['E']),gradient_error=err,control=b['eri_gradient_control'],elapsed=time.perf_counter()-t);assert err<1e-7 and abs(b['E']-a['E'])<1e-8
 # Check common pivots on two neighboring real geometries, using only integral factors.
 bas=basis(tuple(els),kw['name']);z=np.array([Z[e] for e in els],float);_,_,f,m=decompose(x,z,bas,r,1e-10);p=m['pivots'];f.close();v=np.random.default_rng(20).normal(size=x.shape);v-=v.mean(0);v/=np.linalg.norm(v)
 for step in (-.001,.001):
  _,_,f,m=decompose(x+step*v,z,bas,r,1e-9,fixed_pivots=p);f.close();log(test='real_fixed_anchor',step=step,rank=m['rank'],residual=m['max_residual']);assert m['pivots']==p and m['max_residual']<=1e-9
