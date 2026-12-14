"""Extra native E/g tests in diffuse and polarized basis; profile and angular audit."""
import os,sys,json,time,tempfile,traceback
from pathlib import Path
sys.path.insert(0,str(Path(os.environ['ADTS_SOURCE'])/'R12'))
import bootstrap_r12
import numpy as np
from threadpoolctl import threadpool_limits
from numba import set_num_threads
from resources_r12 import JobResources
from gradient_r24 import gradient
from engine_r24 import scf

def main():
 set_num_threads(2);p=Path(os.environ['ADTS_EXT_RESULTS']);results=[];W=np.array([[0.,0.,0.],[1.43,0.,1.1],[-1.43,0.,1.1]])
 q,_=np.linalg.qr(np.random.default_rng(20).normal(size=(3,3)));q[:,0]*=np.linalg.det(q)
 with tempfile.TemporaryDirectory() as tmp,threadpool_limits(limits=2):
  res=JobResources(768,Path(tmp),64)
  for label,e,x,ex in [('OH_minus_diffuse_PBE0',('O','H'),np.array([[0.,0.,0.],[0.,0.,1.85]]),dict(charge=-1,name='6-31+g(d,p)-6d')),('water_GC1_200',('O','H','H'),W,dict(dielectric=78.4,surface_n=200)),('water_GC2_590',('O','H','H'),W,dict(dielectric=78.4,surface_n=590,surface_scheme='lebedev-gc2'))]:
   print('START',label,flush=True);kw=dict(method='pbe0',name='sto-3g',grid=(30,12,24),chol_tol=1e-10,res=res);kw.update(ex)
   try:
    t=time.perf_counter();a,g=gradient(e,x,**kw);t1=time.perf_counter()-t
    v=np.random.default_rng(42).normal(size=x.shape);v-=v.mean(0);v/=np.linalg.norm(v);h=1e-3
    ed=[scf(e,x+s*h*v,**kw)['E'] for s in (-1,1)];fd=(ed[1]-ed[0])/(2*h)
    t=time.perf_counter();b,g2=gradient(e,x@q,**kw);t2=time.perf_counter()-t
    rec=dict(case=label,status='completed',geometry_bohr=x.tolist(),elements=e,basis=kw['name'],method=kw['method'],E=a['E'],norb=a['norb'],rank=a['eri_meta']['rank'],gradient_norm=float(np.linalg.norm(g)),fd_error=abs(fd-np.sum(v*g)),rotation_energy_error=abs(b['E']-a['E']),rotation_gradient_error=float(np.max(abs(g2-g@q))),torque=float(np.linalg.norm(np.cross(x-x.mean(0),g).sum(0))),first_Eg_s=t1,rotated_Eg_s=t2,scf_profile=a['scf_control']['timings'],closure=a['energy_ledger']['closure_error']);rec['directional_pass']=rec['fd_error']<3e-6;rec['angular_pass']=rec['rotation_gradient_error']<1e-5
   except Exception as exc:rec=dict(case=label,status='error',error=str(exc),trace=traceback.format_exc())
   results.append(rec);p.write_text(json.dumps(results,indent=2,default=lambda z:z.item())+'\n');print('RESULT',rec,flush=True)
if __name__=='__main__':main()
