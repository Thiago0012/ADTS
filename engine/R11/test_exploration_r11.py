import bootstrap_r11
import numpy as np,json
from pes_r10 import Cached,refine
from exploration_r11 import discover
# Exactly symmetric two-channel surface. Midpoint is index 2; y=+/-1/sqrt(2) are index-one.
def f(q):
 x,y=q;return (1-x*x)**2+(2*x*x-1)*y*y+y**4,np.array([-4*x*(1-x*x)+4*x*y*y,2*(2*x*x-1)*y+4*y**3])
o=Cached(f);a=refine(o.eg,[0,0],[1,0],gtol=1e-8);p=Cached(f);r=discover(p.eg,[-1,0],[1,0],mesh=9,limit=8,gtol=1e-8,relax=False);print('baseline',a['status'],'new',r['roots'],'evaluations',p.calls);assert a['status']=='higher_index' and len(r['roots'])==2;assert all(abs(abs(z[1])-2**-.5)<1e-5 for z in r['roots']);json.dump(dict(old=a,new=r,old_calls=o.calls,new_calls=p.calls),open('exploration_tests.json','w'),indent=2)
