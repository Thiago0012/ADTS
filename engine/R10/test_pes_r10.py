import bootstrap_r10
import numpy as np,json
from pes_r10 import Cached,trace,refine,psb_update,certificate
from saddle_reference import Oracle,refine as old
from scipy.optimize import root
from pathlib import Path

def curved(q):
 x,y=q;v=y-.9*(1-x*x);return (x*x-1)**2+.8*v*v,np.array([4*x*(x*x-1)+2.88*x*v,1.6*v])
def double(q):
 x,y=q;z=1-x*x;return z*z+(2*x*x-1)*y*y+y**4+.08*y*z*z,np.array([-4*x*z+4*x*y*y-.32*x*y*z,2*(2*x*x-1)*y+4*y**3+.08*z*z])
def triple(q):
 x,y=q;f=x*(x*x-1);return f*f+.5*y*y,np.array([2*f*(3*x*x-1),y])
def narrow(q):
 x,y=q;t=(x-.37)/.035;a=np.exp(-t*t);return .15*(x*x-1)**2+.8*a+.5*y*y,np.array([.6*x*(x*x-1)-1.6*t*a/.035,y])
results={}
for name,fn,offsets in [('curved',curved,[0,.7,-.7]),('double',double,[0,.8,-.8]),('triple',triple,[0]),('narrow',narrow,[0])]:
 o=Cached(fn);runs=[];unique=[]
 for off in offsets:
  path=trace(o.eg,[-1,0],[1,0],[0,off],initial=5,max_samples=33,etol=.001,dtol=.125,relax=True,trust=.6)
  for p in path['peaks'][:4]:
   r=refine(o.eg,p['x'],[1,0],gtol=1e-7,maxiter=50)
   if r['status']=='index1' and all(np.linalg.norm(np.array(r['x'])-q)>1e-4 for q in unique):unique.append(np.array(r['x']))
   runs.append(dict(seed=p,refiner=r))
  print(name,off,'samples',len(path['samples']),'unresolved',len(path['unresolved']),'seeds',len(path['peaks']),flush=True)
  if name not in results:results[name]={'paths':[]}
  results[name]['paths'].append(path)
 results[name].update(calls=o.calls,runs=runs,roots=[q.tolist() for q in unique]);print(name,'roots',unique,'calls',o.calls,flush=True)
# off-index seeds, identical oracle & starting point; compare outcomes and actual call count
comparisons=[]
for fn,seed in [(curved,[-.8,.25]),(curved,[.25,0]),(double,[-.75,.45]),(triple,[-.8,.05]),(triple,[.2,.05])]:
 a=Cached(fn);oo=Oracle(lambda q:a.eg(q)[1]);r0=old(oo,seed,method='fd',gtol=1e-7,maxiter=50,maxdist=2);b=Cached(fn);r1=refine(b.eg,seed,[1,0],gtol=1e-7,maxiter=50);comparisons.append(dict(seed=seed,old_status=r0['status'],new_status=r1['status'],old_calls=a.calls,new_calls=b.calls,new_result=r1));print('comparison',seed,r0['status'],r1['status'],a.calls,b.calls,flush=True)
H=np.array([[2.,.1],[.1,-1.]]);s=np.array([.5,-.2]);y=np.array([.2,.8]);B=psb_update(H,s,y);assert np.linalg.norm(B@s-y)<1e-12
results['comparisons']=comparisons;results['secant_error']=float(np.linalg.norm(B@s-y));Path('synthetic_results.json').write_text(json.dumps(results,indent=2,allow_nan=False));assert len(results['double']['roots'])>=2 and len(results['triple']['roots'])>=2
