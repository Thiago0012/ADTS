"""Analytic explicit gradient of R4 smooth Gaussian continuum at stationary density.
Same energy, radii, normalization, exposure floor as R4. Not SMD. Fixed density here;
Pulay and SCF stationary density contribution supplied by molecular gradient driver.
"""
import numpy as np
from scipy.special import erf
from scipy.linalg import cho_solve
from numba import njit
from gaussian_r5 import coeffs,coulomb
from math import pi
from solvent import RAD,BOHR
from smooth_solvent_r4 import unit_surface

@njit(cache=False)
def pot_primitive(a,b,L,M,A,B,p,s):
 pp=a+b;P=(a*A+b*B)/pp;I,w=coeffs(a,b,L,M,A,B);beta=1/(2*s*s);J=np.zeros((1,3),np.int64);w0=np.array([(beta/pi)**1.5]);return -coulomb(pp,P,I,w,beta,p,J,w0)
@njit(cache=False)
def electron_gradient(x,A,L,ex,co,ns,p,s,owner,q,D):
 G=np.zeros_like(x);n=len(A)
 for k in range(len(p)):
  for i in range(n):
   for j in range(i+1):
    wt=q[k]*D[i,j]*(1 if i==j else 2)
    if abs(wt)<1e-20:continue
    for a in range(ns[i]):
     for b in range(ns[j]):
      aa=ex[i,a];bb=ex[j,b];fac=wt*co[i,a]*co[j,b];ra=x[A[i]];rb=x[A[j]]
      for side in range(2):
       atom=A[i] if side==0 else A[j]
       if atom==owner[k]:continue
       for ax in range(3):
        l=L[i].copy();m=L[j].copy();orig=l[ax] if side==0 else m[ax]
        if side==0:l[ax]+=1
        else:m[ax]+=1
        v=2*(aa if side==0 else bb)*pot_primitive(aa,bb,l,m,ra,rb,p[k],s[k])
        if orig:
         if side==0:l[ax]-=2
         else:m[ax]-=2
         v-=orig*pot_primitive(aa,bb,l,m,ra,rb,p[k],s[k])
        G[atom,ax]+=fac*v;G[owner[k],ax]-=fac*v
 return G

def radial_derivative(r,s):
 # derivative of erf(r/(sqrt(2)*s))/r; stable near zero
 r=np.asarray(r);s=np.asarray(s);a=r/s;out=np.empty_like(a);small=abs(a)<1e-3
 out[small]=np.sqrt(2/np.pi)/s[small]**2*(-a[small]/3+a[small]**3/10-a[small]**5/56)
 v=r[~small];w=s[~small];out[~small]=(np.sqrt(2/np.pi)/w*np.exp(-.5*(v/w)**2)*v-erf(v/(np.sqrt(2)*w)))/v**2
 return out

def exposure(els,x,n,width=.25):
 r=np.array([RAD[e]/BOHR for e in els]);u,s,shift=unit_surface(n);p=(x[:,None,:]+r[:,None,None]*u).reshape(-1,3);owner=np.repeat(np.arange(len(x)),n);dvec=p[:,None]-x[None];d=np.linalg.norm(dvec,axis=-1);t=np.clip(.5+(d-r[None,:])/(2*width),0,1);v=t**3*(10-15*t+6*t*t);dv=30*t*t*(1-t)**2/(2*width);v[np.arange(len(p)),owner]=1;dv[np.arange(len(p)),owner]=0;raw=np.prod(v,axis=1);w=np.maximum(raw,1e-10);dw=np.zeros((len(p),len(x),3));ii=np.arange(len(p))
 for a in range(len(x)):
  other=np.prod(np.delete(v,a,axis=1),axis=1);vec=(other*dv[:,a])[:,None]*dvec[:,a]/np.maximum(d[:,a,None],1e-100);vec[raw<=1e-10]=0.;dw[ii,owner]+=vec;dw[:,a]-=vec
 return p,owner,w,dw,r,shift

def area(els,x,n):
 p,owner,w,dw,r,shift=exposure(els,x,n);fac=4*np.pi*r[owner]**2/n;return float(fac@w),np.einsum('p,pak->ak',fac,dw)

def explicit_gradient(els,x,b,z,field,D,n):
 x=np.asarray(x,float);f=field.f
 if f==0:return np.zeros_like(x)
 p,owner,w,dw,r,shift=exposure(els,x,n);s=field.s
 if np.max(abs(p-field.p))>1e-10 or np.max(abs(w-field.w))>1e-10:raise RuntimeError('Incompatible cavity')
 v=field.Vn+np.einsum('kpq,pq->k',field.W,D,optimize=True);q=-f*cho_solve(field.cf,v);G=electron_gradient(x,*b,p,s,owner,q,D)
 # q^T dV_n
 for a in range(len(x)):
  delta=p-x[a];dist=np.linalg.norm(delta,axis=1);u=delta/np.maximum(dist[:,None],1e-100);vv=(q*z[a]*radial_derivative(dist,s))[:,None]*u;np.add.at(G,owner,vv);G[a]-=vv.sum(axis=0)
 # 1/(2f) q^T dA q. Off diagonal pair interactions; Gaussian self terms constant except exposure.
 ii,jj=np.tril_indices(len(p),-1);delta=p[ii]-p[jj];dist=np.linalg.norm(delta,axis=1);sig=np.sqrt(s[ii]**2+s[jj]**2);vv=(q[ii]*q[jj]/f*radial_derivative(dist,sig))[:,None]*delta/np.maximum(dist[:,None],1e-100);np.add.at(G,owner[ii],vv);np.add.at(G,owner[jj],-vv)
 diag= np.sqrt(1/np.pi)/s + shift/r[owner];G+=np.einsum('p,pak->ak',-.5/f*q*q*diag/w**2,dw,optimize=True)
 return G
