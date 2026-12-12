import bootstrap_r10
import numpy as np,json,time
from pathlib import Path
from pes_r10 import Cached,trace,refine
from search_r9 import chart,classify,same,branch
from paths_r7 import align,distance
from input_r7 import read_xyz,write_xyz
from hf_gradient import gradient
ROOT=Path(__file__).parent;old=ROOT.parent/'R9';els,x=read_xyz(old/'NH3_R.xyz');_,y=read_xyz(old/'NH3_P.xyz');y=align(x,y);m=np.array([14.003074,1.007825,1.007825,1.007825]);x-=np.average(x,axis=0,weights=m);y-=np.average(y,axis=0,weights=m);mid=(x+y)/2;Q,V,s=chart(mid,m)
class Mol:
 def __init__(self):self.calls=0;self.memo={}
 def eg(self,z):
  k=np.asarray(z).tobytes()
  if k not in self.memo:
   self.calls+=1;r,g=gradient(els,z,0,1,'sto-3g');self.memo[k]=r['E'],g
   if self.calls%25==0:print('HF',self.calls,flush=True)
  return self.memo[k]
o=Mol();origin=mid;geom=lambda q:origin+(Q@q).reshape(x.shape);a=V.T@(s*(x-mid).ravel());b=V.T@(s*(y-mid).ravel());print('reconstruction',np.max(abs(geom(a)-x)),np.max(abs(geom(b)-y)),flush=True);assert max(np.max(abs(geom(a)-x)),np.max(abs(geom(b)-y)))<1e-5
# Validate both real endpoints in full space first. Their geometry was archived in R9.
ca,_=classify(o,x,m);cb,_=classify(o,y,m);print('endpoints',ca['kind'],cb['kind'],flush=True)
assert ca['kind']==cb['kind']=='minimum'
# Frozen trace avoids expensive transverse optimization; refine on target PES, not fitted energy.
q=Cached(lambda p:(lambda eg:(eg[0],Q.T@eg[1].ravel()))(o.eg(geom(p))),budget=250)
path=trace(q.eg,a,b,initial=3,max_samples=5,etol=1e-4,dtol=.25,relax=False);print('trace',[(p['t'],p['E']) for p in path['samples']],flush=True)
r=refine(q.eg,path['peaks'][0]['x'],b-a,gtol=1e-7,maxiter=25);z=geom(np.array(r['x']));c,mode=classify(o,z,m);print('saddle',c['kind'],c['gradient_norm'],c['frequencies_cm1'],flush=True)
result=dict(endpoint_a=ca,endpoint_b=cb,path=path,refinement=r,full_classification=c,barrier_kcal=(c['E']-ca['E'])*627.509474,evals=o.calls,geometry=z.tolist(),branch_status='not_run');(ROOT/'nh3_results.json').write_text(json.dumps(result,indent=2));write_xyz(ROOT/'NH3_TS_r10.xyz',els,z,c['kind'])
assert c['kind']=='index1'
