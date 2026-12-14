import bootstrap_r12
import numpy as np,time,json,tempfile
from gradient_r17 import gradient
from resources_r7 import Resources
from scipy.spatial.transform import Rotation
from numba import set_num_threads
from threadpoolctl import threadpool_limits

def main():
 set_num_threads(4);rot=Rotation.from_rotvec([.31,.57,-.23]).as_matrix();x=np.array([[0.,0.,0.],[1.82,.13,.05]]);els=['O','H']
 with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
  r=Resources(1200,td,128);prev=None
  for grid in ((30,12,24),(45,14,28),(60,20,40)):
   kw=dict(charge=-1,method='pbe0',name='sto-3g',grid=grid,res=r,chol_tol=1e-9)
   a,g=gradient(els,x,**kw);b,h=gradient(els,x@rot.T,**kw)
   out=dict(grid=grid,E=a['E'],rotation_energy_error=abs(a['E']-b['E']),rotation_gradient_error=float(np.max(abs(g-h@rot))))
   if prev is not None:out.update(grid_energy_difference=abs(a['E']-prev[0]),grid_gradient_difference=float(np.max(abs(g-prev[1]))))
   prev=(a['E'],g);print(json.dumps(out),flush=True)
if __name__=='__main__':main()
