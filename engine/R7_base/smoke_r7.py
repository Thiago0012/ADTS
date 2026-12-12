import sys,json,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'ADTS_Motor_Integrado_v0.18'/'ADTS_Motor_Independente_v0.17'))
from resources_r7 import Resources
from engine_r7 import scf
from engine_r5 import scf as old
from solvent_r7 import Cavity
import numpy as np
r=Resources(1200,Path.cwd()/'scratch',256);out={}
for name,el,x,method,ba,q,eps in [('H2',('H','H'),[[0,0,-.7],[0,0,.7]],'hf','sto-3g',0,None),('water',('O','H','H'),[[0,0,0],[1.43,0,1.1],[-1.43,0,1.1]],'pbe0','sto-3g',0,None),('water_polar',('O','H','H'),[[0,0,0],[1.43,0,1.1],[-1.43,0,1.1]],'hf','6-31g(d,p)-6d',0,None),('OHminus',('O','H'),[[0,0,0],[0,0,1.83]],'pbe0','sto-3g',-1,78.4)]:
 try:
  t=time.monotonic();kw=dict(charge=q,name=ba,method=method,grid=(18,8,16),dielectric=eps,surface_n=74);a=scf(el,np.array(x),res=r,**kw);b=old(el,np.array(x),eri='chol',**kw);out[name]=dict(new=a,old=b,delta=a['E']-b['E'],seconds=time.monotonic()-t)
 except Exception as e:out[name]=dict(error=repr(e))
 print(name,out[name].get('delta',out[name].get('error')),flush=True);Path('smoke_r7.json').write_text(json.dumps(out,indent=2))
for n in [74,200,400]:
 try:
  x=np.array([[0.,0.,0.]]);radii=np.array([3.]);a=Cavity(x,radii,n,r,'dense');b=Cavity(x,radii,n,r,'cg');p=np.array([.9,0,0]);v=1/np.linalg.norm(a.p-p,axis=1);qa,ea=a.solve(-v);qb,eb=b.solve(-v);out[f'cavity_{n}']=dict(delta=float(abs(v@(qa-qb))*.5),residual=eb,energy=float(.5*v@qb))
 except Exception as e:out[f'cavity_{n}']=dict(error=repr(e))
 print('cavity',n,out[f'cavity_{n}'],flush=True);Path('smoke_r7.json').write_text(json.dumps(out,indent=2))
