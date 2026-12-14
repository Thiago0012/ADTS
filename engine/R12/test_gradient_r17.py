import bootstrap_r12
import numpy as np, tempfile,json
from gradient_r16 import gradient as old
from gradient_r17 import gradient as new
from scf_control_r17 import OrbitalMemory
from resources_r7 import Resources
from numba import set_num_threads
from threadpoolctl import threadpool_limits

def main():
 set_num_threads(4)
 with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
  r=Resources(1024,td,128);m=OrbitalMemory();els=['O','H'];x=np.array([[0.,0.,0.],[1.8,.13,.02]])
  for dx in (0.,.02):
   xx=x.copy();xx[1,0]+=dx;kw=dict(charge=-1,method='pbe0',name='sto-3g',grid=(15,8,16),dielectric=78.4,surface_n=74,chol_tol=1e-9,res=r)
   a,ga=old(els,xx,**kw);b,gb=new(els,xx,**kw,orbital_seed=m.nearest(xx),on_orbitals=m.remember)
   e=abs(a['E']-b['E']);g=float(np.max(abs(ga-gb)));assert e<1e-9 and g<1e-7
   print(json.dumps(dict(dx=dx,energy_error=e,gradient_error=g,old_iterations=a['iterations'],new_iterations=b['iterations'],residual=b['residual'],control=b['scf_control'])),flush=True)
if __name__=='__main__':main()
