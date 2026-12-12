import bootstrap_r11
from engine_r11 import scf
from engine_r9 import scf as oldscf
from resources_r7 import Resources
import numpy as np,json,time
els=('Si','H','H','H','H');x=np.array([[0.,0,0],[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])*1.62
kw=dict(grid=(18,8,16),res=Resources(850,'scratch',64),dielectric=78.4,surface_n=50,chol_tol=1e-9)
a=oldscf(els,x,0,1,'sto-3g','pbe0',**kw);print('old',a['E'],flush=True);b=scf(els,x,0,1,'sto-3g','pbe0',**kw);print('new',b['E'],flush=True);r=dict(old_E=a['E'],new_E=b['E'],delta_E=b['E']-a['E'],electrons=b['electrons'],basis=b['basis'],scf_residual=b['residual']);json.dump(r,open('silicon_tests.json','w'),indent=2);print(r,flush=True)
