"""Fixed radial/product or Lebedev quadrature. Same nodes for E, F and nuclear gradients."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import lebedev_rule
from grid_r17 import BlockGrid as R17, cache_plan as old_plan
from adjoint_r12 import emit

def nodes(order):
 nr,nt,nphi=order;u,w=leggauss(nr);t=(u+1)/2;r=t/(1-t);rw=w/2*r**2/(1-t)**2
 if nphi==1:
  a,aw=lebedev_rule(nt);ang=a.T
 else:
  c,cw=leggauss(nt);phi=np.arange(nphi)*2*np.pi/nphi;ang=np.stack(np.broadcast_arrays(np.sqrt(1-c[:,None]**2)*np.cos(phi),np.sqrt(1-c[:,None]**2)*np.sin(phi),c[:,None]+0*phi),axis=-1).reshape(-1,3);aw=np.repeat(cw,nphi)*2*np.pi/nphi
 return (r[:,None,None]*ang[None]).reshape(-1,3),(rw[:,None]*aw).ravel()

def count(order):return len(nodes(order)[1])
def cache_plan(n,atoms,order,limit,enabled=True):
 points=atoms*count(order);size=8*points*(1+4*n);budget=limit//5
 return dict(points=points,bytes=int(size),budget=int(budget),mode='memory' if enabled and size<=budget else 'stream')
class BlockGrid(R17):
 def __init__(self,els,x,b,order,method,omega=.3,ax=.25,spin=False,res=None,cache=True,accelerated=True):
  # initialize fields explicitly; same R17 evaluator and block ordering
  self.x=x;self.b=b;self.method=method;self.omega=omega;self.ax=ax;self.spin=spin;self.res=res;self.pts,self.weights=nodes(order);self.R=np.linalg.norm(x[:,None]-x[None,:],axis=-1)
  n=len(b[0]);res.check(8*(len(self.pts)*4+res.block*(20*n+10*len(x))+50*n*n),'DFT grid blocks')
  self.cache_info=cache_plan(n,len(x),order,res.limit,cache);self.accelerated=accelerated;self.cached=None;self.builds=0;self.hits=0;self.prepare_s=0.;self.compute_s=0.;self.last=None
  emit(res,'XC_CACHE_PLAN',**self.cache_info)
