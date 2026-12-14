import os,sys,time,json,tempfile
from pathlib import Path
sys.path.insert(0,os.environ['ADTS_SOURCE']+'/R12');import bootstrap_r12
import numpy as np
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from resources_r12 import JobResources
from engine_r25 import scf as direct_scf
from gradient_r25 import gradient as direct_gradient
from engine_r26 import scf
from gradient_r26 import gradient

def main():
 set_num_threads(2);out=[]
 with tempfile.TemporaryDirectory() as tmp,threadpool_limits(limits=2):
  r=JobResources(768,Path(tmp),256)
  for label,els,x in [('H2',('H','H'),np.array([[0.,0.,0.],[0.,0.,1.4]])),('H2O',('O','H','H'),np.array([[0.,0.,0.],[1.43,0.,1.1],[-1.43,0.,1.1]]))]:
   kw=dict(name='sto-3g',method='lc-lda-pbec',omega=.3,grid=(40,23,1),chol_tol=1e-10,res=r);print('START',label,flush=True);a,g=direct_gradient(els,x,**kw);b,g2=gradient(els,x,**kw)
   t=time.perf_counter();a,g=direct_gradient(els,x,**kw);td=time.perf_counter()-t;t=time.perf_counter();b,g2=gradient(els,x,**kw);tc=time.perf_counter()-t
   rng=np.random.default_rng(25);v=rng.normal(size=x.shape);v-=v.mean(0);v/=np.linalg.norm(v);h=5e-4;fd=(scf(els,x+h*v,**kw)['E']-scf(els,x-h*v,**kw)['E'])/(2*h)
   rec=dict(case=label,energy=b['E'],direct_energy=a['E'],energy_error=abs(a['E']-b['E']),gradient_error=float(np.max(abs(g-g2))),fd_error=abs(fd-np.sum(g2*v)),lr=b['lr_eri_meta'],direct_warm_s=td,chol_warm_s=tc,passed=abs(a['E']-b['E'])<1e-8 and np.max(abs(g-g2))<1e-6 and abs(fd-np.sum(g2*v))<3e-6);out.append(rec);Path(os.environ['ADTS_CHOL_RESULTS']).write_text(json.dumps(out,indent=2,default=lambda z:z.item())+'\n');print(rec,flush=True)
if __name__=='__main__':main()
