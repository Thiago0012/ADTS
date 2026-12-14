import bootstrap_r12
from engine_r17 import scf as old
from engine_r18 import scf
from resources_r7 import Resources
from orbital_r18 import Chart
from scipy.linalg import eigh
import numpy as np, tempfile,json,time
from numba import set_num_threads
set_num_threads(2)
def log(**d):print(json.dumps(d),flush=True)
with tempfile.TemporaryDirectory() as td:
 r=Resources(1000,td,128)
 for method in ('hf','pbe0'):
  for a,b in [(2.,2.),(3.,3.),(4.,4.),(2.5,2.51),(3.,4.)]:
   x=np.array([[0,0,0],[a,0,0],[a,b,0],[0,b,0.]])
   kw=dict(method=method,grid=(20,10,20),maxiter=40,res=r,chol_tol=1e-9)
   for mode,fn in [('R17',old),('R18',scf)]:
    try:
     d=fn(['H']*4,x,**kw);log(test='H4',method=method,a=a,b=b,mode=mode,E=d['E'],cycles=d['iterations'],trust=d['scf_control'].get('trust_region_used'),residual=d['residual'],calls=d['scf_control']['timings']['fock_calls'])
    except Exception as e:log(test='H4',method=method,a=a,b=b,mode=mode,error=str(e))
