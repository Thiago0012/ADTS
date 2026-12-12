import bootstrap_r11
import numpy as np,json
from optimize_r11 import minimize_molecule
# analytically known invariant triatomic model. Saddle at r=2.0, minima r=1.5/2.5.
class Mol:
 def __init__(self):self.calls=0
 def eg(self,x):
  self.calls+=1;a=x[1]-x[0];b=x[2]-x[0];r=np.linalg.norm(a);s=np.linalg.norm(b);u=a/r;v=b/s;c=u@v;f=(r-1.5)*(r-2.5);E=f*f+.2*(s-1.8)**2+.2*c*c;ga=2*f*(2*r-4)*u+.4*c*(v-c*u)/r;gb=.4*(s-1.8)*v+.4*c*(u-c*v)/s;return E,np.array([-ga-gb,ga,gb])
o=Mol();x=np.array([[0.,0.,0.],[2.,0.,0.],[0.,1.8,0.]]);z,r=minimize_molecule(o,x,np.ones(3),gtol=1e-6,maxcycles=20);print(r['success'],r['classification']['kind'],r['classification']['gradient_norm'],o.calls,flush=True);assert r['success'] and any(t['action']=='escape_negative_curvature' for t in r['history']);json.dump(dict(result=r,calls=o.calls,x=z.tolist()),open('optimizer_tests.json','w'),indent=2)
