import bootstrap_r12
from grid_r18 import BlockGrid,cache_plan
from grid_derivative_r18 import grid_gradient
from basis_r7 import basis
from resources_r7 import Resources
from threadpoolctl import threadpool_limits
from numba import set_num_threads
import tempfile,numpy as np,json
set_num_threads(4)
with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
 r=Resources(900,td,128);els=['Si','O'];x=np.array([[0.,0.,0.],[2.8,.4,-.2]]);b=basis(tuple(els),'6-31+g(d,p)-6d');z=np.random.default_rng(4).normal(size=(len(b[0]),4));D=z@z.T*.001;order=(20,23,1)
 def energy(xx,cache):
  obj=BlockGrid(els,xx,b,order,'pbe0',res=r,cache=cache);e,V,n=obj.compute(D);obj.release();return e,V,n
 a=energy(x,True);c=energy(x,False);e,g=grid_gradient(x,b,D,order,block=128);v=np.random.default_rng(18).normal(size=x.shape);v-=v.mean(0);v/=np.linalg.norm(v);h=1e-4;fd=(energy(x+h*v,True)[0]-energy(x-h*v,True)[0])/(2*h)
 print(json.dumps(dict(test='lebedev_contract',energy_mismatch=abs(a[0]-e),cache_stream_E=abs(a[0]-c[0]),cache_stream_V=float(np.max(abs(a[1]-c[1]))),directional_FD_error=abs(fd-float(np.sum(v*g))),translation=float(np.max(abs(g.sum(0)))),plans=[cache_plan(233,17,q,96000*1024**2) for q in [(45,14,28),(75,41,1),(100,65,1),(120,77,1)]])),flush=True)
 assert abs(a[0]-e)<1e-9 and np.max(abs(a[1]-c[1]))<1e-12 and abs(fd-np.sum(v*g))<1e-6
