import bootstrap
from pathlib import Path
import numpy as np,json,time
from gradient_r9 import gradient
from resources_r7 import Resources
from input_r7 import read_xyz
from search_r9 import OracleEG,search,rank_graph
root=Path('nh3_integrated');root.mkdir(exist_ok=True);res=Resources(800,root/'scratch',128);e,x=read_xyz('NH3_R.xyz');_,y=read_xyz('NH3_P.xyz');kw=dict(name='sto-3g',method='hf',charge=0,mult=1,chol_tol=1e-9,res=res)
t=time.monotonic();r,g=gradient(e,x,**kw);print('slow',r['E'],np.linalg.norm(g),time.monotonic()-t,flush=True)
r2,g2=gradient(e,x,fast=True,**kw);print('fast',r2['E'],np.linalg.norm(g2),time.monotonic()-t,flush=True)
err={'energy_error':abs(r['E']-r2['E']),'gradient_error_max':float(np.max(abs(g-g2))),'slow_gradient_norm':float(np.linalg.norm(g)),'fast_gradient_norm':float(np.linalg.norm(g2))};print(err,flush=True);(root/'fast_control.json').write_text(json.dumps(err,indent=2));assert err['energy_error']<1e-9 and err['gradient_error_max']<1e-7
# independent molecular control, only two minima supplied
m=np.array([14.003074,1.007825,1.007825,1.007825]);o=OracleEG(e,dict(kw,fast=True),root,2000);r=search(o,[('R',x),('P',y)],m,root,images=5,candidates=1,maxiter=100);print('DONE',r['status'],o.calls,flush=True)
