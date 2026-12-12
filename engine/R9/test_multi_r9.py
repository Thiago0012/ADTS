"""Synthetic invariant triatomic PES with three minima and two saddles. No claim of chemistry."""
import bootstrap
import numpy as np,json
from pathlib import Path
from search_r9 import search
class Model:
 def __init__(self):self.els=['H','H','H'];self.pid='synthetic_invariant_triatomic_v1';self.calls=0;self.reused=0
 def eg(self,x):
  self.calls+=1
  a=x[1]-x[0];b=x[2]-x[0];r=np.linalg.norm(a);s=np.linalg.norm(b);u=a/r;v=b/s;c=u@v
  roots=np.array([1.3,1.9,2.5]);z=r-roots;f=np.prod(z);df=z[0]*z[1]+z[0]*z[2]+z[1]*z[2]
  E=8*f*f+.2*(s-1.8)**2+.2*c*c
  ga=16*f*df*u+.4*c*(v-c*u)/r;gb=.4*(s-1.8)*v+.4*c*(u-c*v)/s
  return E,np.array([-ga-gb,ga,gb])
root=Path('synthetic_multi');root.mkdir(exist_ok=True);o=Model();st=[(f'M{i}',np.array([[0.,0.,0.],[r,0.,0.],[0.,1.8,0.]])) for i,r in enumerate((1.3,1.9,2.5))];r=search(o,st,np.ones(3),root,images=5,candidates=2,maxiter=200);print(r['status'],len(r['nodes']),len(r['edges']),o.calls);print([(p['endpoints'],p['status']) for p in r['pairs']]);assert len(r['nodes'])==3 and len(r['edges'])==2;assert r['rankings'];print('PASS')
