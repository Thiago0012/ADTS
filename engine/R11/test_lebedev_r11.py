import bootstrap_r11
from surface_r11 import *
from solvent_r11 import Cavity
from resources_r7 import Resources
import json
res=Resources(700,'scratch',64);out={}
for n in (50,110,194,350,590):
 for scheme in ('fibonacci','lebedev'):
  c=Cavity(np.zeros((1,3)),np.array([3.]),n,res,'dense',scheme=scheme);en=[]
  for d in np.random.default_rng(8).normal(size=(12,3)):
   a=.9*d/np.linalg.norm(d);r=np.linalg.norm(c.p-a,axis=1);v=erf(r/(np.sqrt(2)*c.s))/r;q,_=c.solve(-v);en.append(.5*v@q)
  out[f'{scheme}_{n}']=dict(max_error=float(max(abs(np.array(en)-sphere_exact(3,.9,np.inf)))),rotation_span=float(np.ptp(en)),mean=float(np.mean(en)))
print(json.dumps(out,indent=2));open('lebedev_tests.json','w').write(json.dumps(out,indent=2))
