import bootstrap_r12
import numpy as np,tempfile,json
from engine_r18 import scf
from resources_r7 import Resources
from memory_r18 import PersistentMemory
from numba import set_num_threads
set_num_threads(4)
with tempfile.TemporaryDirectory() as td:
 r=Resources(1200,td,128);m=PersistentMemory(td+'/orb','test')
 x=np.array([[0,0,0],[0,0,4.]])
 for method in ('hf','pbe0'):
  k=dict(method=method,res=r,grid=(20,10,20),chol_tol=1e-9,stability_check=True)
  a=scf(['H','H'],x,**k);print(json.dumps(dict(test='spin_stability',method=method,control=a['scf_control'])),flush=True)
 x=np.array([[0,0,0],[2.,0,0],[2.,2.,0],[0,2.,0]])
 a=scf(['H']*4,x,method='pbe0',grid=(20,10,20),res=r,maxiter=40,on_orbitals=m.remember);print(json.dumps(dict(test='automatic_recovery',E=a['E'],control=a['scf_control'])),flush=True)
 m2=PersistentMemory(td+'/orb','test');assert len(m2.items)==1 and np.array_equal(m2.items[0][0],x);assert len(PersistentMemory(td+'/orb','other').items)==0
 print(json.dumps(dict(test='persistent_memory',status='PASS',loaded=len(m2.items))),flush=True)
