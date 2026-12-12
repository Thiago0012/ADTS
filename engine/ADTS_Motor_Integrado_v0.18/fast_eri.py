"""Experimental same STO-3G s/p integrals, no changed Hamiltonian. Scalar Hermite R up to degree 4."""
import numpy as np
from math import pi,sqrt,erf,exp
from numba import njit,prange
from cholesky import prepare_pairs
@njit(inline='always')
def fv(T,a):
 if T<1.0:
  f=np.zeros(5)
  term=1.
  for k in range(19):
   for m in range(5):f[m]+=term/(2*m+2*k+1)
   term*=-T/(k+1)
  f0,f1,f2,f3,f4=f[0],f[1],f[2],f[3],f[4]
 else:
  f0=.5*sqrt(pi/T)*erf(sqrt(T));q=exp(-T);t=2*T
  f1=(f0-q)/t;f2=(3*f1-q)/t;f3=(5*f2-q)/t;f4=(7*f3-q)/t
 b=-2*a;return (f0,b*f1,b*b*f2,b*b*b*f3,b*b*b*b*f4)
@njit(inline='always')
def powi(x,n):
 if n==0:return 1.
 if n==1:return x
 if n==2:return x*x
 if n==3:return x*x*x
 return x*x*x*x
@njit(inline='always')
def rr(t,u,v,x,y,z,f):
 n=t+u+v;xx=powi(x,t);yy=powi(y,u);zz=powi(z,v);r=xx*yy*zz*f[n]
 if t>=2:r+=t*(t-1)*.5*powi(x,t-2)*yy*zz*f[n-1]
 if u>=2:r+=u*(u-1)*.5*xx*powi(y,u-2)*zz*f[n-1]
 if v>=2:r+=v*(v-1)*.5*xx*yy*powi(z,v-2)*f[n-1]
 if n==4:
  if t==4 or u==4 or v==4:r+=3*f[2]
  elif (t==2 and u==2) or (t==2 and v==2) or (u==2 and v==2):r+=f[2]
 return r
@njit(cache=True)
def calc(k,l,counts,ps,P,ix,ws,nn):
 val=0.
 for m in range(counts[k]):
  p=ps[k,m];px,py,pz=P[k,m];nk=nn[k,m]
  for o in range(counts[l]):
   q=ps[l,o];a=p*q/(p+q);x=px-P[l,o,0];y=py-P[l,o,1];z=pz-P[l,o,2];f=fv(a*(x*x+y*y+z*z),a);nl=nn[l,o];v=0.
   for i in range(nk):
    wi=ws[k,m,i]
    if wi==0:continue
    t,u,w=ix[k,m,i]
    for j in range(nl):
     wj=ws[l,o,j]
     if wj==0:continue
     a0,b0,c0=ix[l,o,j]
     if (a0+b0+c0)%2:wj=-wj
     v+=wi*wj*rr(t+a0,u+b0,w+c0,x,y,z,f)
   val+=v*(2*pi**2.5/(p*q*sqrt(p+q)))
 return val
@njit(cache=True,parallel=True)
def build(n,ij,counts,ps,P,ix,ws,nn,screen):
 N=len(ij);g=np.zeros((n,n,n,n));bound=np.empty(N)
 for k in prange(N):bound[k]=sqrt(max(0.,calc(k,k,counts,ps,P,ix,ws,nn)))
 # triangular work distributed by flattened index
 for kk in prange(N*(N+1)//2):
  k=int((sqrt(8.*kk+1.)-1.)*.5);l=kk-k*(k+1)//2
  if bound[k]*bound[l]<screen:continue
  i,j=ij[k];a,b=ij[l];v=calc(k,l,counts,ps,P,ix,ws,nn)
  g[i,j,a,b]=g[j,i,a,b]=g[i,j,b,a]=g[j,i,b,a]=g[a,b,i,j]=g[b,a,i,j]=g[a,b,j,i]=g[b,a,j,i]=v
 return g

def install():
 import engine_r5 as e
 old=e.integrals
 def integral(elements,x,name='sto-3g',screen=1e-10,ghost=None):
  if name!='sto-3g':return old(elements,x,name,screen,ghost)
  b=e.basis(tuple(elements),name);z=np.array([e.Z[a] for a in elements],float);x=np.asarray(x).reshape(-1,3)
  if ghost is not None:z[np.asarray(ghost,bool)]=0
  n=len(b[0]);i,j=np.triu_indices(len(x),1);d=np.linalg.norm(x[i]-x[j],axis=1)
  if np.min(d,initial=np.inf)<.35 or n**4*8>1e9:raise ValueError('collision or memory')
  S,h,ij,*args=prepare_pairs(x,z,*b);g=build(n,ij,*args,screen)
  return S,h,g,float(np.sum(z[i]*z[j]/d))
 e.integrals=integral
 return old
