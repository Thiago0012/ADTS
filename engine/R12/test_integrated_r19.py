import bootstrap_r12
import numpy as np,tempfile,time,json
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from resources_r7 import Resources
from gradient_r18 import gradient as old
from gradient_r19 import gradient as new
from engine_r19 import scf
set_num_threads(4)
def log(**kw): print(json.dumps(kw),flush=True)
with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
 r=Resources(1200,td,128)
 for els,x,charge,method,name,solv in [(['H','H'],[[0,0,0],[0,0,1.4]],0,'hf','sto-3g',False),(['O','H'],[[0,0,0],[.2,.1,1.83]],-1,'pbe0','6-31+g(d,p)-6d',True),(['Si','H','H','H','H'],[[0,0,0],[1.61,1.61,1.61],[-1.61,-1.61,1.61],[-1.61,1.61,-1.61],[1.61,-1.61,-1.61]],0,'hf','sto-3g',False)]:
  x=np.array(x,float);kw=dict(charge=charge,method=method,name=name,res=r,chol_tol=1e-9,grid=(20,10,20));
  if solv:kw.update(dielectric=78.4,surface_n=74)
  t=time.monotonic();a,g=old(els,x,**kw);told=time.monotonic()-t
  t=time.monotonic();b,h=new(els,x,**kw);tnew=time.monotonic()-t
  delta=float(np.max(abs(g-h)));log(test='molecular',elements=els,method=method,basis=name,solvent=solv,energy=b['E'],energy_error=abs(a['E']-b['E']),gradient_error=delta,rank_old=a['eri_meta']['rank'],rank_new=b['eri_meta']['rank'],old_s=told,new_s=tnew,translation=float(np.max(abs(h.sum(0)))));assert abs(a['E']-b['E'])<1e-8 and delta<1e-7
  v=np.random.default_rng(19).normal(size=x.shape);v/=np.linalg.norm(v);step=1e-3;ep=scf(els,x+step*v,**kw);em=scf(els,x-step*v,**kw);err=abs((ep['E']-em['E'])/(2*step)-np.sum(h*v));log(test='molecular_fd',elements=els,error=float(err),step=step,pivots_same=ep['eri_meta']['pivots']==em['eri_meta']['pivots']);assert err<2e-6
