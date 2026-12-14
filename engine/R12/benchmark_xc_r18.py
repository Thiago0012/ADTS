"""Fixed-density XC derivative benchmark on archived 17-atom geometry; small grid only."""
import bootstrap_r12
from grid_derivative_r17 import grid_gradient as old
from grid_derivative_r18 import grid_gradient as new
from input_r18 import read_xyz
from basis_r7 import basis
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from pathlib import Path
import time,numpy as np,json
set_num_threads(4)
with threadpool_limits(limits=1):
 els,x=read_xyz(Path(__file__).resolve().parents[1]/'R7_base/examples/routes/C_TS1_R.xyz');b=basis(tuple(els),'6-31+g(d,p)-6d');n=len(b[0]);rng=np.random.default_rng(18);a=rng.normal(size=(n,10));D=a@a.T*.0001;grid=(8,6,12)
 # compile the shared AO Hessian kernel, then compare complete XC derivative on same grid
 from grid_kernel_r17 import prepare_ao_hessian
 prepare_ao_hessian(x[:2],x,*b)
 times=[];out=[]
 for label,fn in [('R17',old),('R18',new)]:
  t=time.monotonic();e,g=fn(x,b,D,grid,block=128);dt=time.monotonic()-t;times.append(dt);out.append((e,g));print(json.dumps(dict(label=label,norb=n,points=len(x)*np.prod(grid).item(),seconds=dt,E=e)),flush=True)
 print(json.dumps(dict(speedup=times[0]/times[1],energy_error=abs(out[0][0]-out[1][0]),gradient_error=float(np.max(abs(out[0][1]-out[1][1]))))),flush=True)
 assert np.max(abs(out[0][1]-out[1][1]))<1e-10
