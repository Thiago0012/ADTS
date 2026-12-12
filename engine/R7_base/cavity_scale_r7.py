import sys,json,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent;R6=ROOT.parent/'ADTS_Motor_Integrado_v0.18';sys.path.insert(0,str(R6/'ADTS_Motor_Independente_v0.17'))
from resources_r7 import Resources
from solvent_r7 import Cavity
from solvent import RAD,BOHR
from scipy.special import erf
import numpy as np
from threadpoolctl import threadpool_limits
from basis_r7 import Z
rows=json.load(open(R6/'inputs.json'));a=next(v for v in rows if v['name']=='C_TS2_R');x=np.array(a['x']);els=a['el'];z=np.array([Z[e] for e in els],float);r=Resources(1000,ROOT/'scratch',128);rad=np.array([RAD[e]/BOHR for e in els]);out={}
with threadpool_limits(limits=2):
 for n in [200,400]:
  t=time.monotonic();c=Cavity(x,rad,n,r,'dense');dist=np.linalg.norm(c.p[:,None,:]-x[None,:,:],axis=2);v=np.divide(erf(dist/(np.sqrt(2)*c.s[:,None])),dist,out=np.sqrt(2/np.pi)/c.s[:,None]*np.ones_like(dist),where=dist>1e-14)@z;q,err=c.solve(-v);out[str(n)]=dict(points=len(q),residual=err,energy_surrogate_Eh=float(.5*v@q),seconds=time.monotonic()-t,warning='Nuclear point-charge surrogate only, not molecular solvation energy');print(n,out[str(n)],flush=True);Path('cavity_scale_r7.json').write_text(json.dumps(out,indent=2));del c
