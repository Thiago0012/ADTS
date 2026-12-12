import bootstrap
import numpy as np,json,time
from pathlib import Path
from input_r7 import read_xyz
from resources_r7 import Resources
from fast_eri import install
from engine_r5 import scf
from solvent_r7 import BlockField
import smooth_solvent_r4 as sm
from paths_r7 import align
root=Path('real_inputs');out=Path('real_diagnostic');out.mkdir(exist_ok=True);res=Resources(1000,out/'scratch',256);install();sm.SmoothField=lambda els,x,b,z,eps,n:BlockField(els,x,b,z,eps,n,res,'dense')
e,x=read_xyz(root/'INT1.xyz');_,y=read_xyz(root/'INT04.xyz');y=align(x,y);_,mid=read_xyz(root/'INT04_selected_mid.xyz');mid=align(x,mid);u=y-x;u/=np.linalg.norm(u);h=.002
# Directional force on the selected geometric candidate at the same electronic protocol as R8. Two independent SCF calls.
for label,z in [('mid_plus',mid+h*u),('mid_minus',mid-h*u)]:
 t=time.monotonic();print('BEGIN',label,flush=True);o,d=scf(e,z,-2,1,'sto-3g','pbe0',grid=(24,10,20),eri='dense',dielectric=78.4,surface_n=200,details=True);d['field'].close();o.update(seconds=time.monotonic()-t);(out/(label+'.json')).write_text(json.dumps(o,indent=2));print(label,o['E'],o['seconds'],flush=True)
a=json.loads((out/'mid_plus.json').read_text());b=json.loads((out/'mid_minus.json').read_text());d=dict(step_bohr=h,direction=u.tolist(),directional_derivative=(a['E']-b['E'])/(2*h),description='Full SCF finite difference, fixed R8 candidate, not optimized or certified TS');(out/'result.json').write_text(json.dumps(d,indent=2));print(d['directional_derivative'],flush=True)
