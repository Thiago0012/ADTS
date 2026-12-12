import bootstrap_r11
import numpy as np,json,time
from engine_r11 import scf
from resources_r7 import Resources
from mesh_r11 import audit
from pathlib import Path
els=('O','H');x=np.array([[0.,0.,0.],[0.,0.,1.85]]);y=np.array([[0.,0.,0.],[0.,0.,2.05]]);res=Resources(850,'scratch',128);log=[]
def ev(z,n):
 r=scf(els,z,-1,1,'6-31+g(d,p)-6d','pbe0',grid=(18,8,16),res=res,dielectric=78.4,surface_n=n,chol_tol=1e-9);log.append(dict(n=n,bond_bohr=float(np.linalg.norm(z[1]-z[0])),E=r['E'],solvation=r['solvation_electrostatic'],residual=r['residual']));Path('mesh_partial.json').write_text(json.dumps(log,indent=2));print(log[-1],flush=True);return r['E'],None
r=audit(ev,[('OHminus_near_eq',x),('OHminus_stretch',y)],[50,100,200,400]);Path('mesh_tests.json').write_text(json.dumps(r,indent=2));print(r['checks'],r['passed'],flush=True)
