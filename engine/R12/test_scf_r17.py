"""Reproducible R16/R17 regression; no external quantum backend."""
import bootstrap_r12
import numpy as np, json, time, tempfile
from engine_r16 import scf as old
from engine_r17 import scf as new
from resources_r7 import Resources
from scf_control_r17 import OrbitalMemory
from numba import set_num_threads
from threadpoolctl import threadpool_limits

def main():
 set_num_threads(4)
 with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
  r=Resources(2048,td,128);m=OrbitalMemory();els=['O','H','H'];x=np.array([[0,0,0],[1.43,1.1,0],[-1.43,1.1,0.]])
  for dx in (0.,.02,.05):
   xx=x.copy();xx[1,0]+=dx;kw=dict(method='pbe0',grid=(20,10,20),name='sto-3g',res=r,dielectric=78.4,surface_n=74,chol_tol=1e-9)
   t=time.monotonic();a=old(els,xx,**kw);ta=time.monotonic()-t
   t=time.monotonic();b=new(els,xx,**kw,orbital_seed=m.nearest(xx),on_orbitals=m.remember);tb=time.monotonic()-t
   assert abs(a['E']-b['E'])<1e-9 and b['residual']<1e-8
   print(json.dumps(dict(dx=dx,E_old=a['E'],E_new=b['E'],old_iter=a['iterations'],new_iter=b['iterations'],old_time=ta,new_time=tb,control=b['scf_control'])),flush=True)
if __name__=='__main__':main()
