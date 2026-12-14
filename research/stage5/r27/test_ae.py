import os,sys,json,time,tempfile
from pathlib import Path
sys.path.insert(0,os.environ['ADTS_SOURCE']+'/R12');import bootstrap_r12
import numpy as np
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from resources_r12 import JobResources
from gradient_r24 import gradient
from ae_r27 import PairDelta,fit

def main():
 set_num_threads(2);rows=[];model=PairDelta((('H','H'),));els=('H','H')
 with tempfile.TemporaryDirectory() as tmp,threadpool_limits(limits=2):
  res=JobResources(768,Path(tmp),256)
  for distance in (1.4,1.15,1.75,2.15,1.55,1.95):
   x=np.array([[0.,0.,0.],[0.,0.,distance]]);kw=dict(name='sto-3g',grid=(50,29,1),chol_tol=1e-10,res=res);t=time.perf_counter();a,g=gradient(els,x,method='pbe',**kw);b,h=gradient(els,x,method='pbe0',**kw);rows.append(dict(family='H2',elements=els,x=x.tolist(),charge=0,mult=1,base_E=a['E'],ref_E=b['E'],base_g=g.tolist(),ref_g=h.tolist(),distance=distance,seconds=time.perf_counter()-t));print('H2',distance,flush=True)
 theta,info=fit(model,rows[:4]);ea,ga=model.evaluate(els,rows[0]['x'],theta);a=rows[0];hold=[]
 for r in rows[4:]:
  e,g=model.evaluate(els,r['x'],theta);d0=(r['base_E']-a['base_E'])-(r['ref_E']-a['ref_E']);d1=d0+e-ea;g0=np.asarray(r['base_g'])-np.asarray(r['ref_g']);g1=g0+g;v=np.array([[0.,0.,-.5],[0.,0.,.5]]);x=np.asarray(r['x']);h=1e-5;fd=(model.evaluate(els,x+h*v,theta)[0]-model.evaluate(els,x-h*v,theta)[0])/(2*h)
  hold.append(dict(distance=r['distance'],base_relative_error_kcal=abs(d0)*627.509474,corrected_relative_error_kcal=abs(d1)*627.509474,base_gradient_error=float(np.max(abs(g0))),corrected_gradient_error=float(np.max(abs(g1))),correction_fd_error=abs(fd-np.sum(g*v))))
 try:model.evaluate(('O','H'),rows[0]['x'],theta);reject=False
 except ValueError:reject=True
 out=dict(scope='H2 within-family interpolation only: native PBE -> native PBE0; not independent chemical validation or transferable parametrization',rows=rows,fit=info,coefficients=theta.tolist(),holdout=hold,untrained_pair_rejected=reject);Path(os.environ['ADTS_AE_RESULTS']).write_text(json.dumps(out,indent=2)+'\n');print(hold,flush=True)
if __name__=='__main__':main()
