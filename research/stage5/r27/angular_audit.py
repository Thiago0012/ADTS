import os,sys,json,time
from pathlib import Path
sys.path.insert(0,os.environ['ADTS_SOURCE']+'/R12')
import bootstrap_r12
import numpy as np
from gradient_r24 import gradient
from resources_r12 import JobResources
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from tempfile import TemporaryDirectory

def main():
 set_num_threads(2);q,_=np.linalg.qr(np.random.default_rng(20).normal(size=(3,3)));q[:,0]*=np.linalg.det(q);W=np.array([[0.,0.,0.],[1.43,0.,1.1],[-1.43,0.,1.1]])
 cases=[('H2O_vac',('O','H','H'),W,{}),('OH-_diffuse',('O','H'),np.array([[0.,0.,0.],[0.,0.,1.85]]),dict(charge=-1,name='6-31+g(d,p)-6d')),('H2O_GC2',('O','H','H'),W,dict(dielectric=78.4,surface_n=590,surface_scheme='lebedev-gc2'))];out=[]
 with TemporaryDirectory() as tmp,threadpool_limits(limits=2):
  res=JobResources(768,Path(tmp),256)
  for label,els,x,extra in cases:
   for grid in [(75,41,1),(100,65,1)]:
    print('START',label,grid,flush=True);kw=dict(method='pbe0',name='sto-3g',grid=grid,chol_tol=1e-10,res=res);kw.update(extra);t=time.perf_counter();a,g=gradient(els,x,**kw);b,g2=gradient(els,x@q,**kw);r=dict(case=label,grid=grid,geometry_bohr=x.tolist(),rotation=q.tolist(),energy=a['E'],rotation_E_error=abs(a['E']-b['E']),rotation_g_error=float(np.max(abs(g2-g@q))),seconds=time.perf_counter()-t,components={k:float(np.max(abs(np.array(b['gradient_components'][k])-np.array(v)@q))) for k,v in a['gradient_components'].items()});r['passed']=r['rotation_g_error']<=1e-5;out.append(r);Path(os.environ['ADTS_ANGULAR_RESULTS']).write_text(json.dumps(out,indent=2)+'\n');print(r,flush=True)
    if r['passed']:break
if __name__=='__main__':main()
