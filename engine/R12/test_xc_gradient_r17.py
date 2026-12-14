import bootstrap_r12
import numpy as np,json,time
from grid_derivative_r9 import ao_all as ao_ref,grid_gradient as grad_ref
from grid_derivative_r17 import ao_all,grid_gradient
from basis_r7 import basis
from numba import set_num_threads
from threadpoolctl import threadpool_limits

def main():
 rng=np.random.default_rng(71);set_num_threads(4)
 with threadpool_limits(limits=1):
  b=basis(('Si','O'),'6-31+g(d,p)-6d');x=np.array([[0.,0.,0.],[2.9,.2,.3]]);p=rng.normal(size=(128,3));p[0]=x[0];q=rng.normal(size=(len(b[0]),5));D=q@q.T*.01
  errors=[float(np.max(abs(a-b))) for a,b in zip(ao_ref(p,x,b),ao_all(p,x,b))];assert max(errors)<1e-10
  for spin in (False,True):
   dens=np.array([.7*D,.3*D]) if spin else D
   a,g=grad_ref(x,b,dens,(8,6,12),'pbe0',spin=spin);b2,g2=grid_gradient(x,b,dens,(8,6,12),'pbe0',spin=spin)
   err=float(np.max(abs(g-g2)));assert abs(a-b2)<1e-10 and err<1e-10
   print(json.dumps(dict(spin=spin,AO_errors=errors,XC_energy_error=abs(a-b2),XC_gradient_error=err)),flush=True)
  els=['Si','O','H','O','H','O','H','O','Si','O','H','O','H','O','H','O','H'];x=rng.normal(size=(17,3))*3.;b=basis(tuple(els),'6-31+g(d,p)-6d');p=rng.normal(size=(128,3));times={}
  for label,f in [('reference',ao_ref),('optimized_1',ao_all),('optimized_4',ao_all)]:
   set_num_threads(1 if label=='optimized_1' else 4);ts=[]
   for _ in range(3):
    t=time.perf_counter();r=f(p,x,b);ts.append(time.perf_counter()-t)
   times[label]=ts
   if label=='reference':ref=r
   else:assert all(np.allclose(a,b,rtol=1e-11,atol=1e-11) for a,b in zip(ref,r))
  print(json.dumps(dict(test='AO Hessians only; 233 AO; 128 points',times=times)),flush=True)
if __name__=='__main__':main()
