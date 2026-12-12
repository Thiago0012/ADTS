import bootstrap
import numpy as np,json,time
from pathlib import Path
from search_r9 import search,rank_graph
from input_r7 import read_xyz
from hf_gradient import gradient
from paths_r7 import distance
class HFOracle:
 def __init__(self,els):self.els=els;self.pid='HF-STO3G-historical-exact';self.calls=0;self.reused=0;self.memo={}
 def eg(self,x):
  key=np.asarray(x).tobytes()
  if key in self.memo:return self.memo[key]
  if self.calls>=1600:raise RuntimeError('budget')
  self.calls+=1;r,g=gradient(self.els,x,0,1,'sto-3g');self.memo[key]=r['E'],g
  if self.calls%20==0:print('HF evaluations',self.calls,flush=True)
  return r['E'],g
root=Path('nh3_workflow');root.mkdir(exist_ok=True);e,x=read_xyz('NH3_R.xyz');_,y=read_xyz('NH3_P.xyz');o=HFOracle(e);m=np.array([14.003074,1.007825,1.007825,1.007825]);r=search(o,[('R',x),('P',y)],m,root,images=3,candidates=1,maxiter=80);print('DONE',r['status'],o.calls,flush=True)
