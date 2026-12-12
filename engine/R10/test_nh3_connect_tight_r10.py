import bootstrap_r10
from pathlib import Path
import numpy as np,json
from hf_gradient import gradient
from input_r7 import read_xyz
from search_r9 import classify,same,distance
from branch_r10 import descend
class Mol:
 def __init__(self):self.calls=0;self.memo={}
 def eg(self,x):
  k=x.tobytes()
  if k not in self.memo:
   self.calls+=1;r,g=gradient(els,x,0,1,'sto-3g');self.memo[k]=r['E'],g
   if self.calls%50==0:print('EG',self.calls,flush=True)
  return self.memo[k]
old=Path('../R9');els,a=read_xyz(old/'NH3_R.xyz');_,b=read_xyz(old/'NH3_P.xyz');data=json.load(open('nh3_results.json'));x=np.array(data['geometry']);m=np.array([14.003074,1.007825,1.007825,1.007825]);o=Mol();c,mode=classify(o,x,m);runs=json.load(open('nh3_connect_first.json'))['runs'][:2]
for step in (.04,):
 for sign in (-1,1):
  r=descend(o,x,c,mode,m,sign,max_step=step,maxiter=200,local_tol=.06);runs.append(r);print('branch',step,sign,r['status'],r.get('pre_polish_gradient'),o.calls,flush=True);r['distance_to_supplied_A']=distance(np.array(r['x']),a) if 'x' in r else None;r['distance_to_supplied_B']=distance(np.array(r['x']),b) if 'x' in r else None;Path('nh3_connect.json').write_text(json.dumps(dict(runs=runs,tight_run_calls=o.calls),indent=2))
valid=all(r['status']=='minimum_recovered' for r in runs) and all(len(runs[k]['path'])!=len(runs[k+2]['path']) or any(not np.array_equal(a['x'],b['x']) for a,b in zip(runs[k]['path'],runs[k+2]['path'])) for k in range(2)) and all(same(np.array(runs[k]['x']),runs[k]['classification'],np.array(runs[k+2]['x']),runs[k+2]['classification']) for k in range(2));match=valid and ((same(np.array(runs[0]['x']),runs[0]['classification'],a,data['endpoint_a']) and same(np.array(runs[1]['x']),runs[1]['classification'],b,data['endpoint_b'])) or (same(np.array(runs[0]['x']),runs[0]['classification'],b,data['endpoint_b']) and same(np.array(runs[1]['x']),runs[1]['classification'],a,data['endpoint_a'])));Path('nh3_connect.json').write_text(json.dumps(dict(runs=runs,tight_run_calls=o.calls,first_run_calls=295,step_agreement=bool(valid),matches_requested=bool(match)),indent=2));print('DONE',valid,match,o.calls,flush=True)
