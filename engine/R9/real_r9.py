import bootstrap
from pathlib import Path
import json,time,sys
import numpy as np
from input_r7 import read_xyz
from resources_r7 import Resources
from gradient_r9 import gradient
from engine_r9 import scf
# Inputs copied from the previous benchmark. No ORCA TS used to choose or optimize.
W=Path(__file__).parent;res=Resources(1600,W/'scratch_real',256)
root=W/'real_inputs';out=W/'real_results';out.mkdir(exist_ok=True)
kw=dict(grid=(24,10,20),res=res,dielectric=78.4,surface_n=200,chol_tol=1e-8)
for name in sys.argv[1:] or ['INT1','INT03_selected_mid','INT04_selected_mid']:
 e,x=read_xyz(root/(name+'.xyz'));t=time.monotonic();print('BEGIN',name,flush=True)
 try:
  r,g=gradient(e,x,-2,1,'sto-3g','pbe0',**kw);d=dict(result=r,gradient=g.tolist(),max_gradient=float(np.max(abs(g))),seconds=time.monotonic()-t);(out/(name+'.json')).write_text(json.dumps(d,indent=2));print(name,r['E'],np.linalg.norm(g),d['seconds'],flush=True)
 except Exception as ex:
  import traceback;traceback.print_exc();(out/(name+'.failed.json')).write_text(json.dumps({'error':repr(ex)}))
