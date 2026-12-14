import os,sys,time,json,tempfile
from pathlib import Path
sys.path.insert(0,os.environ['ADTS_SOURCE']+'/R12');import bootstrap_r12
import numpy as np
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from resources_r12 import JobResources
from gradient_r24 import gradient
from molecular_math_r22 import molecular
from input_r24 import read_xyz
from adts_el import MASS
from equivalence_r27 import compare
class O:
 def __init__(self,els,kw):self.els=els;self.kw=kw;self.memo={};self.calls=0;self.report=None
 def eg(self,x):
  key=np.asarray(x,dtype='<f8').tobytes()
  if key not in self.memo:
   if self.calls>=140:raise RuntimeError('Evaluation budget exhausted')
   a,g=gradient(self.els,x,**self.kw);self.memo[key]=(a['E'],g);self.calls+=1
  return self.memo[key]
def main():
 set_num_threads(2);out=[];ts=[];source=Path(os.environ.get('ADTS_R24_EVIDENCE','/mnt/data/adts_r24'))
 with tempfile.TemporaryDirectory() as tmp,threadpool_limits(limits=2):
  res=JobResources(768,Path(tmp),256)
  for label,folder,stem,method,disp in [('HF',source/'cli','nh3_ts','hf','none'),('PBE-D2',source/'transfer','nh3_pbe_d2','pbe','d2')]:
   els,x=read_xyz(folder/(stem+'.final.xyz'));m=np.array([MASS[e] for e in els]);modes=json.loads((folder/(stem+'.modes.json')).read_text());mode=np.array(modes['modes_cartesian_bohr_per_sqrt_amu'][0]);s=json.loads((folder/(stem+'.summary.json')).read_text());c=s.get('classification') or s['refinement']['classification'];t=dict(elements=els,charge=0,mult=1,x=x.tolist(),classification=c,mode=mode.tolist());ts.append(t);kw=dict(method=method,dispersion=disp,name='sto-3g',grid=(30,12,24),chol_tol=1e-8,res=res);o=O(els,kw);ends=[]
   for sign in [-1,1]:
    start=time.perf_counter();print('START',label,sign,flush=True);y,r,_=molecular(o,x+sign*.50*mode,m,'minimum',gtol=1e-5,maxiter=30);e=dict(x=y.tolist(),classification=r['classification'],sign=sign,calls=o.calls,seconds=time.perf_counter()-start);ends.append(e);print('END',label,sign,e['classification']['kind'],e['classification']['E'],o.calls,flush=True)
    Path(os.environ['ADTS_TRANSFER_RESULTS']).write_text(json.dumps(dict(partial=True,completed=out,current=dict(label=label,ts=t,endpoints=ends)),indent=2,default=lambda z:z.item())+'\n')
   out.append(dict(label=label,ts=t,endpoints=ends))
  comp=compare(ts[0],ts[1],m,out[0]['endpoints'],out[1]['endpoints']);Path(os.environ['ADTS_TRANSFER_RESULTS']).write_text(json.dumps(dict(partial=False,completed=out,comparison=comp),indent=2,default=lambda z:z.item())+'\n');print(comp,flush=True)
if __name__=='__main__':main()
