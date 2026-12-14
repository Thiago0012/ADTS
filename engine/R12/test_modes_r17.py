import bootstrap_r12
import json,tempfile,numpy as np
from engine_r16 import scf as reference
from engine_r17 import scf
from resources_r7 import Resources
from scf_control_r17 import OrbitalMemory
from numba import set_num_threads
from threadpoolctl import threadpool_limits

def main():
 set_num_threads(4)
 with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
  res=Resources(1024,td,128)
  for label,els,x,kw in [
   ('HF singlet',['H','H'],[[0.,0.,0.],[0.,0.,1.4]],dict(method='hf')),
   ('PBE unrestricted doublet',['O','H'],[[0.,0.,0.],[1.8,.1,0.]],dict(method='pbe',mult=2,unrestricted=True)),
   ('PBE0 GC2',['O','H','H'],[[0.,0.,0.],[1.43,1.1,0.],[-1.43,1.1,0.]],dict(method='pbe0',dielectric=78.4,surface_n=110,surface_scheme='lebedev-gc2'))]:
   x=np.asarray(x);m=OrbitalMemory();kw.update(name='sto-3g',grid=(15,8,16),res=res,chol_tol=1e-9)
   a=reference(els,x,**kw);b=scf(els,x,**kw,on_orbitals=m.remember);c=scf(els,x,**kw,scf_mode='legacy',grid_cache=False)
   err=max(abs(a['E']-b['E']),abs(a['E']-c['E']));assert err<1e-9 and b['residual']<1e-8
   print(json.dumps(dict(test=label,energy_error=err,old_iter=a['iterations'],adaptive_iter=b['iterations'],legacy_iter=c['iterations'],S2=b['S2'],residual=b['residual'])),flush=True)
   if label=='HF singlet':
    # Force a rejected seed. It must fall back to a fresh core guess, not return stale energy.
    seed=m.nearest(x);bad=(seed[0]+5.,seed[1]);v=scf(els,x,**kw,orbital_seed=bad);assert v['scf_control']['guess']=='core' and abs(v['E']-a['E'])<1e-9
    print(json.dumps(dict(test='rejected geometry seed',status='PASS')),flush=True)
if __name__=='__main__':main()
