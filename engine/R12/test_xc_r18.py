import bootstrap_r12
import json,tempfile,time,numpy as np
from scipy.spatial.transform import Rotation
from resources_r7 import Resources
from basis_r7 import basis
from grid_r18 import BlockGrid
from grid_derivative_r17 import grid_gradient as old
from grid_derivative_r18 import grid_gradient as new
from engine_r18 import scf
from input_r18 import read_xyz
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from pathlib import Path
set_num_threads(4)
def log(**kw):print(json.dumps(kw),flush=True)
with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
 r=Resources(1500,td,256);els=['Si','O'];x=np.array([[.1,.2,-.1],[2.8,.7,-.3]]);b=basis(tuple(els),'6-31+g(d,p)-6d');rng=np.random.default_rng(18);A=rng.normal(size=(len(b[0]),5));D=A@A.T*.005;order=(15,8,16)
 for spin in (False,True):
  dd=np.array([D*.6,D*.4]) if spin else D
  eo,go=old(x,b,dd,order,spin=spin,block=256);en,gn=new(x,b,dd,order,spin=spin,block=256)
  log(test='xc_contraction',spin=spin,E_error=abs(eo-en),g_error=float(np.max(abs(go-gn))));assert np.max(abs(go-gn))<1e-10
 # isolate XC on an actual silicate anion using converged native HF density.
 root=Path(__file__).resolve().parents[1]/'R7_base/examples/routes';els,x=read_xyz(root/'C_TS1_R.xyz');ids=[8,9,10,11,12,13,14,16];els=[els[i] for i in ids];x=x[ids];b=basis(tuple(els),'sto-3g');a,d=scf(els,x,method='hf',charge=-1,res=r,details=True,chol_tol=1e-9);D=d['P'].sum(0);d['g'].close();rot=Rotation.from_rotvec([.43,-.72,.31]).as_matrix();T=np.eye(len(b[0]));j=0
 while j<len(b[0]):
  if b[1][j].sum()==1:assert np.array_equal(b[1][j:j+3],np.eye(3));T[j:j+3,j:j+3]=rot;j+=3
  else:assert b[1][j].sum()==0;j+=1
 prev=None
 for order in ((45,14,28),(75,41,1),(100,65,1),(120,77,1)):
  t=time.monotonic();e,g=new(x,b,D,order,block=256);ee,gg=new(x@rot.T,b,T@D@T.T,order,block=256);log(test='silicate_XC_frozen_HF_density',grid=order,E=e,rotation_E=abs(ee-e),rotation_g=float(np.max(abs(gg@rot-g))),adjacent_g=float(np.max(abs(g-prev))) if prev is not None else None,seconds=time.monotonic()-t);prev=g
