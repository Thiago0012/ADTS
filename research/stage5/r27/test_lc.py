import os,sys,time,json,tempfile
from pathlib import Path
sys.path.insert(0,os.environ['ADTS_SOURCE']+'/R12');import bootstrap_r12
import numpy as np
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from resources_r12 import JobResources
from engine_r25 import scf
from gradient_r25 import gradient
from lr_exchange_r25 import LongRangeExchange
from basis_r7 import basis

def main():
 set_num_threads(2);res=[];rng=np.random.default_rng(16)
 with tempfile.TemporaryDirectory() as tmp,threadpool_limits(limits=2):
  r=JobResources(768,Path(tmp),256)
  for label,els,x in [('H2',('H','H'),np.array([[0.,0.,0.],[0.,0.,1.4]])),('H2O',('O','H','H'),np.array([[0.,0.,0.],[1.43,0.,1.1],[-1.43,0.,1.1]]))]:
   kw=dict(name='sto-3g',method='lc-lda-pbec',omega=.3,grid=(40,23,1),chol_tol=1e-10,res=r);print('START',label,flush=True);t=time.perf_counter();a,g=gradient(els,x,**kw);cold=time.perf_counter()-t;t=time.perf_counter();b,g2=gradient(els,x,**kw);warm=time.perf_counter()-t
   v=rng.normal(size=x.shape);v-=v.mean(0);v/=np.linalg.norm(v);fd=[]
   for h in (1e-3,5e-4):
    E1=scf(els,x+h*v,**kw)['E'];E2=scf(els,x-h*v,**kw)['E'];fd.append(abs((E1-E2)/(2*h)-np.sum(v*g)))
   q,_=np.linalg.qr(rng.normal(size=(3,3)));q[:,0]*=np.linalg.det(q);c,g3=gradient(els,x@q,**kw)
   rec=dict(case=label,elements=els,x=x.tolist(),grid=kw['grid'],omega=.3,energy=a['E'],ledger=a['energy_ledger'],residual=a.get('residual'),gradient=g.tolist(),fd_errors=fd,repeat_E_error=abs(a['E']-b['E']),repeat_g_error=float(np.max(abs(g-g2))),rotation_g_error=float(np.max(abs(g3-g@q))),cold_s=cold,warm_s=warm,passed=max(fd)<3e-6 and abs(a['E']-b['E'])<1e-10);res.append(rec);Path(os.environ['ADTS_LC_RESULTS']).write_text(json.dumps(res,indent=2,default=lambda z:z.item())+'\n');print(rec,flush=True)
if __name__=='__main__':main()
