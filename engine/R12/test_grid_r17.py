"""Independent reference vs optimized grid generation and cache, no changed quadrature."""
import bootstrap_r12
import numpy as np, time, tempfile, json
from grid_r9 import BlockGrid as Ref
from grid_r17 import BlockGrid,cache_plan
from basis_r7 import basis
from resources_r7 import Resources
from numba import set_num_threads
from threadpoolctl import threadpool_limits

def main():
 set_num_threads(4);rng=np.random.default_rng(71)
 with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
  r=Resources(1024,td,128);els=['Si','O'];x=np.array([[0.,0.,0.],[2.9,.2,.3]]);b=basis(tuple(els),'6-31+g(d,p)-6d');n=len(b[0]);Q=rng.normal(size=(n,5));D=Q@Q.T*.01
  args=(els,x,b,(12,8,16),'pbe0',.3,.25,False,r)
  a=Ref(*args);g=BlockGrid(*args);errors=np.zeros(3)
  for ba,bb in zip(a.blocks(),g.generate(),strict=True):
   errors=np.maximum(errors,[np.max(abs(u-v)) for u,v in zip(ba,bb)])
  E,V,ne=a.compute(D);E2,V2,ne2=g.compute(D);E3,V3,ne3=g.compute(D)
  assert abs(E-E2)<1e-10 and np.max(abs(V-V2))<1e-10 and abs(ne-ne2)<1e-10
  assert E2==E3 and np.array_equal(V2,V3) and ne2==ne3
  assert g.builds==1 and g.hits==1
  s=BlockGrid(*args,cache=False);E4,V4,ne4=s.compute(D);assert E4==E2 and np.array_equal(V4,V2) and s.cached is None
  print(json.dumps(dict(test='SiO diffuse d',n=n,block_max_abs=errors.tolist(),energy_error=abs(E-E2),potential_error=float(np.max(abs(V-V2))),grid_electron_error=abs(ne-ne2),cache=g.stats(),stream=s.stats())),flush=True)
  # same synthetic D, unrestricted spin functional
  args2=(els,x,b,(12,8,16),'pbe0',.3,.25,True,r);P=np.array([.7*D,.3*D]);a=Ref(*args2);g=BlockGrid(*args2);E,V,ne=a.compute(P);E2,V2,ne2=g.compute(P)
  assert abs(E-E2)<1e-10 and np.max(abs(V-V2))<1e-10
  print(json.dumps(dict(test='spin XC',energy_error=abs(E-E2),potential_error=float(np.max(abs(V-V2))))),flush=True)
  # Benchmark full Rota C basis on 2048 actual quadrature points from one atom, no private geometry required in release.
  els=['Si','O','H','O','H','O','H','O','Si','O','H','O','H','O','H','O','H'];x=rng.normal(size=(17,3))*3.;b=basis(tuple(els),'6-31+g(d,p)-6d');args=(els,x,b,(45,14,28),'pbe0',.3,.25,False,r);a=Ref(*args);g=BlockGrid(*args,cache=False)
  import itertools
  times={};ref=[]
  for label,obj in [('reference',a),('optimized_1',g),('optimized_4',g)]:
   set_num_threads(1 if label=='optimized_1' else 4);t=[]
   for _ in range(3):
    t0=time.perf_counter();bs=list(itertools.islice(obj.blocks(),16));t.append(time.perf_counter()-t0)
   times[label]=t
   if label=='reference':ref=bs
   else:
    assert all(np.allclose(u,v,rtol=1e-11,atol=1e-11) for ba,bb in zip(ref,bs) for u,v in zip(ba,bb))
  print(json.dumps(dict(test='233 AO synthetic geometry; 2048 points; warm JIT',n=len(b[0]),times=times,cache_plan=cache_plan(len(b[0]),17,(45,14,28),96_000*1024**2))),flush=True)
if __name__=='__main__':main()
