"""Pilot fixed-cavity electrostatic conductor model, not SMD or calibrated COSMO.
Geometry-dependent surface tessellation is discontinuous: single points only.
"""
import numpy as np
from scipy.special import erf
from scipy.linalg import cho_factor,cho_solve
from gaussian import njit,prange,coeffs,coulomb
from math import pi
RAD={'H':1.20,'He':1.40,'C':1.70,'N':1.55,'O':1.52,'F':1.47,'Na':2.27,'Al':1.84,'Si':2.10,'Cl':1.75} # pilot cavity radii in angstrom, not SMD parameters
BOHR=.529177210903

def sphere(n):
 j=np.arange(n)+.5;z=1-2*j/n;t=np.pi*(3-np.sqrt(5))*j;return np.column_stack([np.sqrt(1-z*z)*np.cos(t),np.sqrt(1-z*z)*np.sin(t),z])

def cavity(x,r,n):
 u=sphere(n);points=[];width=[]
 for i in range(len(x)):
  p=x[i]+r[i]*u;d=np.linalg.norm(p[:,None]-x[None,:],axis=-1);d[:,i]=np.inf;mask=np.all(d>=r[None,:],axis=1);points.extend(p[mask]);width.extend(np.repeat(.5*r[i]*np.sqrt(4*np.pi/n),np.sum(mask)))
 return np.array(points),np.array(width)

def matrix(p,s):
 r=np.linalg.norm(p[:,None]-p[None,:],axis=-1);w=np.sqrt(s[:,None]**2+s[None,:]**2);A=np.divide(erf(r/(np.sqrt(2)*w)),r,out=np.sqrt(2/np.pi)/w,where=r>1e-14);return A

@njit(cache=False,parallel=True)
def ao_potential(x,A,L,ex,co,ns,p,s):
 n=len(A);out=np.zeros((len(p),n,n));J=np.zeros((1,3),np.int64)
 for k in prange(len(p)):
  beta=1/(2*s[k]**2);w0=np.array([(beta/pi)**1.5]);
  for i in range(n):
   for j in range(i+1):
    v=0.
    for a in range(ns[i]):
     for b in range(ns[j]):
      aa=ex[i,a];bb=ex[j,b];pp=aa+bb;P=(aa*x[A[i]]+bb*x[A[j]])/pp;I,w=coeffs(aa,bb,L[i],L[j],x[A[i]],x[A[j]]);v-=co[i,a]*co[j,b]*coulomb(pp,P,I,w,beta,p[k],J,w0)
    out[k,i,j]=out[k,j,i]=v
 return out

class ReactionField:
 def __init__(self,els,x,b,z,eps,n=74):
  if not np.isfinite(eps) or eps<1 or n<24:raise ValueError('Invalid dielectric or surface size')
  self.f=1-1/eps;self.p,self.s=cavity(x,np.array([RAD[e]/BOHR for e in els]),n);self.A=matrix(self.p,self.s);self.cf=cho_factor(self.A);self.W=ao_potential(x,*b,self.p,self.s);r=np.linalg.norm(self.p[:,None]-x[None,:],axis=-1);self.Vn=(erf(r/(np.sqrt(2)*self.s[:,None]))/r)@z
 def compute(self,D):
  v=self.Vn+np.einsum('kpq,pq->k',self.W,D,optimize=True);q=-self.f*cho_solve(self.cf,v);return .5*float(v@q),np.einsum('k,kpq->pq',q,self.W,optimize=True),dict(surface_points=len(q),induced_charge=float(q.sum()),surface_residual=float(np.linalg.norm(self.A@q+self.f*v)))
