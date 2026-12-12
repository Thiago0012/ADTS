import bootstrap_r11
from pathlib import Path
import numpy as np,json,time
from input_r7 import read_xyz,write_xyz
from hf_gradient import gradient
from optimize_r11 import minimize_molecule
from molecular_r11 import pair
from vibrations_r10 import classify
from search_r9 import distance
class Mol:
 def __init__(self):self.calls=0;self.memo={};self.els=('N','H','H','H');self.pid='NH3_historical_HF_STO3G'
 def eg(self,z):
  k=np.asarray(z).tobytes()
  if k not in self.memo:
   r,g=gradient(self.els,z,0,1,'sto-3g');self.calls+=1;self.memo[k]=r['E'],g
  return self.memo[k]
o=Mol();m=np.array([14.003074,1.007825,1.007825,1.007825]);_,a=read_xyz('../R9/NH3_R.xyz');_,b=read_xyz('../R9/NH3_P.xyz');_,s=read_xyz('../R10/NH3_TS_r10.xyz');x,info=minimize_molecule(o,s,m,gtol=1e-5,maxcycles=20,trust=.3);out=dict(escape_test=info,closest_endpoint=min(distance(a,x)[0],distance(b,x)[0]),evals_escape=o.calls);Path('real_tests.json').write_text(json.dumps(out,indent=2));print('escape',info['success'],info['classification']['gradient_norm'],out['closest_endpoint'],o.calls,flush=True);assert info['success'];write_xyz('NH3_escaped_min.xyz',o.els,x,'HF minimum recovered from supplied saddle');c,_=classify(o,a,m);d,_=classify(o,b,m);assert c['kind']==d['kind']=='minimum';r=pair(o,a,b,m,mesh=5,candidates=2,relax=False,maxiter=40,connect=True);out.update(pair=r,evals_total=o.calls);Path('real_tests.json').write_text(json.dumps(out,indent=2));print('saddles',[(t['classification']['kind'],t['verified']) for t in r['candidates']],o.calls,flush=True)
