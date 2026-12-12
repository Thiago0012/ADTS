"""Smooth Gaussian conductor pilot inspired by SWIG, not canonical SWIG/COSMO/SMD."""
import numpy as np
from scipy.special import erf
from scipy.linalg import cho_factor,cho_solve
from functools import lru_cache
from solvent import RAD,BOHR,sphere,matrix,ao_potential
@lru_cache(None)
def unit_surface(n):
 u=sphere(n);s=np.full(n,.5*np.sqrt(4*np.pi/n));A=matrix(u,s);v=erf(1/(np.sqrt(2)*s))
 from scipy.optimize import brentq
 lo=-np.linalg.eigvalsh(A)[0]+1e-9;hi=max(1.,n)
 def f(t):return v@np.linalg.solve(A+t*np.eye(n),v)-1
 shift=brentq(f,lo,hi,xtol=1e-12);return u,s,shift

def surface(x,r,n,width=.25):
 if n<24 or width<=0:raise ValueError('Invalid surface')
 if len(x)*n>2000:raise MemoryError('Cavity point budget')
 u,s,shift=unit_surface(n);p=(x[:,None,:]+r[:,None,None]*u).reshape(-1,3);sig=(r[:,None]*s).ravel();owner=np.repeat(np.arange(len(x)),n)
 d=np.linalg.norm(p[:,None]-x[None],axis=-1);t=np.clip(.5+(d-r[None,:])/(2*width),0,1);w=t**3*(10-15*t+6*t*t);w[np.arange(len(p)),owner]=1.;w=np.prod(w,axis=1);w=np.maximum(w,1e-10)
 A=matrix(p,sig);diag=np.diag(A)+shift/r[owner];A[np.diag_indices_from(A)]+=shift/r[owner]+diag*(1/w-1)
 return p,sig,A,w
class SmoothField:
 def __init__(self,els,x,b,z,eps,n=74):
  if not np.isfinite(eps) or eps<1:raise ValueError('Invalid dielectric')
  self.f=1-1/eps;self.p,self.s,self.A,self.w=surface(x,np.array([RAD[e]/BOHR for e in els]),n);self.cf=cho_factor(self.A);self.W=ao_potential(x,*b,self.p,self.s);r=np.linalg.norm(self.p[:,None]-x[None],axis=-1);self.Vn=(np.divide(erf(r/(np.sqrt(2)*self.s[:,None])),r,out=np.sqrt(2/np.pi)/self.s[:,None]*np.ones_like(r),where=r>1e-14))@z
 def compute(self,D):
  v=self.Vn+np.einsum('kpq,pq->k',self.W,D,optimize=True);q=-self.f*cho_solve(self.cf,v);return .5*float(v@q),np.einsum('k,kpq->pq',q,self.W,optimize=True),dict(surface_points=len(q),induced_charge=float(q.sum()),surface_residual=float(np.linalg.norm(self.A@q+self.f*v)),exposure_sum=float(sum(self.w)))
