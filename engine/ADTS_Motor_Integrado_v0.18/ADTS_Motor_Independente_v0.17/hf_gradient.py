"""All-electron HF Cartesian gradients using analytic Gaussian derivative recurrence.
The reference density is stationary; includes Pulay term. No screened gradient integrals.
Restricted to s/p bases in this implementation (d-orbital gradients deliberately rejected).
"""
import numpy as np
from numba import njit
from gaussian import overlap,kinetic,coeffs,nuclear,coulomb
from engine import basis,scf
from basis_data import Z
@njit(cache=False)
def one(a,b,L,M,A,B,x,z):
 p=a+b;P=(a*A+b*B)/p;I,w=coeffs(a,b,L,M,A,B)
 s=overlap(a,b,L,M,A,B);t=kinetic(a,b,L,M,A,B);v=np.zeros(len(x))
 for c in range(len(x)):v[c]=z[c]*nuclear(p,P,I,w,x[c])
 return s,t,v
@njit(cache=False)
def two(a,b,c,d,L,M,N,O,A,B,C,D):
 p=a+b;q=c+d;P=(a*A+b*B)/p;Q=(c*C+d*D)/q;I,w=coeffs(a,b,L,M,A,B);J,u=coeffs(c,d,N,O,C,D)
 return coulomb(p,P,I,w,q,Q,J,u)
@njit(cache=False)
def one_derivative(a,b,L,M,A,B,x,z,which,k):
 ang=L.copy() if which==0 else M.copy();l=ang[k];ang[k]+=1
 if which==0:s,t,v=one(a,b,ang,M,A,B,x,z);alpha=a
 else:s,t,v=one(a,b,L,ang,A,B,x,z);alpha=b
 s*=2*alpha;t*=2*alpha;v*=2*alpha
 if l:
  ang[k]-=2
  if which==0:ss,tt,vv=one(a,b,ang,M,A,B,x,z)
  else:ss,tt,vv=one(a,b,L,ang,A,B,x,z)
  s-=l*ss;t-=l*tt;v-=l*vv
 return s,t,v
@njit(cache=False)
def two_derivative(ex,ang,cent,which,k):
 l=ang[which,k];ang[which,k]+=1
 a,b,c,d=ex;v=2*ex[which]*two(a,b,c,d,ang[0],ang[1],ang[2],ang[3],cent[0],cent[1],cent[2],cent[3]);ang[which,k]-=1
 if l:
  ang[which,k]-=1;v-=l*two(a,b,c,d,ang[0],ang[1],ang[2],ang[3],cent[0],cent[1],cent[2],cent[3]);ang[which,k]+=1
 return v
@njit(cache=False)
def electronic_grad(x,z,A,L,ex,co,ns,P,W):
 n=len(A);D=P[0]+P[1];G=np.zeros_like(x);ij=np.zeros((n*(n+1)//2,2),np.int64);pair_index=0
 for i in range(n):
  for j in range(i+1):
   ij[pair_index,0]=i;ij[pair_index,1]=j;pair_index+=1;f=1 if i==j else 2
   for a in range(ns[i]):
    for b in range(ns[j]):
     a0=ex[i,a];b0=ex[j,b];weight=f*co[i,a]*co[j,b]
     for which in range(2):
      atom=A[i] if which==0 else A[j]
      for k in range(3):
       s,t,v=one_derivative(a0,b0,L[i],L[j],x[A[i]],x[A[j]],x,z,which,k)
       G[atom,k]+=weight*(D[i,j]*(t+np.sum(v))-W[i,j]*s)
       for c in range(len(x)):G[c,k]-=weight*D[i,j]*v[c]
 for u in range(len(ij)):
  i,j=ij[u]
  for v in range(u+1):
   k,l=ij[v];ids=np.array([i,j,k,l]);wt=0.
   for p0 in range(2):
    for p1 in range(2):
     aa,bb=(i,j) if p0==0 else (j,i);cc,dd=(k,l) if p1==0 else (l,k)
     # two pair orders, equal weight by density symmetry
     wt+=D[aa,bb]*D[cc,dd]-P[0,aa,cc]*P[0,bb,dd]-P[1,aa,cc]*P[1,bb,dd]
   wt/=((2 if i==j else 1)*(2 if k==l else 1)*(2 if u==v else 1))
   if abs(wt)<1e-18:continue
   ang=L[ids].copy();cent=x[A[ids]];atoms=A[ids]
   # All centers on same nucleus: derivative identically zero.
   if atoms[0]==atoms[1] and atoms[0]==atoms[2] and atoms[0]==atoms[3]:continue
   for a in range(ns[i]):
    for b in range(ns[j]):
     for c in range(ns[k]):
      for d in range(ns[l]):
       ee=np.array([ex[i,a],ex[j,b],ex[k,c],ex[l,d]]);w=wt*co[i,a]*co[j,b]*co[k,c]*co[l,d]
       for which in range(3):
        if atoms[which]==atoms[3]:continue
        for axis in range(3):
         dg=w*two_derivative(ee,ang,cent,which,axis);G[atoms[which],axis]+=dg;G[atoms[3],axis]-=dg
 for a in range(len(x)):
  for b in range(a):
   diff=x[a]-x[b];v=-z[a]*z[b]*diff/np.linalg.norm(diff)**3;G[a]+=v;G[b]-=v
 return G

def gradient(elements,x,charge=0,mult=1,name='sto-3g'):
 x=np.asarray(x,float).reshape(-1,3);b=basis(tuple(elements),name)
 if np.max(np.sum(b[1],axis=1))>1:raise ValueError('Analytic HF gradients currently restricted to s/p AOs')
 out,d=scf(elements,x,charge,mult,name,'hf',details=True,screen=0.)
 W=np.zeros_like(d['S'])
 for n,C,eps in zip([out['na'],out['nb']],d['C'],d['eps']):W+=(C[:,:n]*eps[:n])@C[:,:n].T
 g=electronic_grad(x,np.array([Z[a] for a in elements],float),*b,d['P'],W)
 return out,g
