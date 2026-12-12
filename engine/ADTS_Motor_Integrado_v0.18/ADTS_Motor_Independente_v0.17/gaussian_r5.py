from math import pi,exp,sqrt,erf
import numpy as np
from numba import njit,prange
@njit(cache=False)
def herm(a,b,i,j,A,B):
 p=a+b; P=(a*A+b*B)/p
 c=np.zeros(i+j+3);c[0]=exp(-a*b/p*(A-B)**2)
 for k in range(i+j):
  d=np.zeros_like(c); delta=P-(A if k<i else B)
  for t in range(k+2):d[t]=delta*c[t]+(c[t-1]/(2*p) if t>0 else 0)+(t+1)*c[t+1]
  c=d
 return c
@njit(cache=False)
def overlap(a,b,L,M,A,B):
 v=(pi/(a+b))**1.5
 for k in range(3):v*=herm(a,b,L[k],M[k],A[k],B[k])[0]
 return v
@njit(cache=False)
def kinetic(a,b,L,M,A,B):
 v=b*(2*np.sum(M)+3)*overlap(a,b,L,M,A,B)
 for k in range(3):
  m=M.copy();m[k]+=2;v-=2*b*b*overlap(a,b,L,m,A,B)
  if M[k]>=2:
   m=M.copy();m[k]-=2;v-=.5*M[k]*(M[k]-1)*overlap(a,b,L,m,A,B)
 return v
@njit(cache=False)
def boysvec(T,n):
 f=np.zeros(n+1)
 if T>20:
  f[0]=.5*sqrt(pi/T)*erf(sqrt(T))
  for m in range(n):f[m+1]=((2*m+1)*f[m]-exp(-T))/(2*T)
 else:
  for m in range(n+1):
   s=1.; term=1.
   for k in range(1,150):
    term*=T/(m+k+.5);s+=term
    if term<1e-16*s:break
   f[m]=exp(-T)*s/(2*m+1)
 return f
@njit(cache=False)
def R(t,u,v,n,D,f):
 if t==0 and u==0 and v==0:return f[n]
 if t>0:return D[0]*R(t-1,u,v,n+1,D,f)+((t-1)*R(t-2,u,v,n+1,D,f) if t>1 else 0.)
 if u>0:return D[1]*R(t,u-1,v,n+1,D,f)+((u-1)*R(t,u-2,v,n+1,D,f) if u>1 else 0.)
 return D[2]*R(t,u,v-1,n+1,D,f)+((v-1)*R(t,u,v-2,n+1,D,f) if v>1 else 0.)
@njit(cache=False)
def coeffs(a,b,L,M,A,B):
 e0=herm(a,b,L[0],M[0],A[0],B[0]);e1=herm(a,b,L[1],M[1],A[1],B[1]);e2=herm(a,b,L[2],M[2],A[2],B[2]);n=(L[0]+M[0]+1)*(L[1]+M[1]+1)*(L[2]+M[2]+1)
 idx=np.zeros((n,3),np.int64);w=np.zeros(n);k=0
 for t in range(L[0]+M[0]+1):
  for u in range(L[1]+M[1]+1):
   for v in range(L[2]+M[2]+1):
    idx[k,0]=t;idx[k,1]=u;idx[k,2]=v;w[k]=e0[t]*e1[u]*e2[v];k+=1
 return idx,w
@njit(cache=False)
def nuclear(p,P,I,w,C):
 D=P-C;order=int(I[-1,0]+I[-1,1]+I[-1,2]);f=boysvec(p*np.dot(D,D),order)
 for n in range(order+1):f[n]*=(-2*p)**n
 val=0.
 for i in range(len(w)):
  t,u,v=I[i];val+=w[i]*R(t,u,v,0,D,f)
 return -2*pi/p*val
@njit(cache=False)
def coulomb(p,P,I,w,q,Q,J,z,omega=-1.):
 a=p*q/(p+q);scale=1. if omega<0 else omega/sqrt(omega*omega+a);a*=scale*scale;D=P-Q;order=int(I[-1,0]+I[-1,1]+I[-1,2]+J[-1,0]+J[-1,1]+J[-1,2]);f=boysvec(a*np.dot(D,D),order)
 for n in range(order+1):f[n]*=(-2*a)**n
 val=0.
 for i in range(len(w)):
  if w[i]==0:continue
  for j in range(len(z)):
   if z[j]==0:continue
   t,u,v=I[i]+J[j];val+=w[i]*z[j]*(-1.)**(J[j,0]+J[j,1]+J[j,2])*R(t,u,v,0,D,f)
 return scale*2*pi**2.5/(p*q*sqrt(p+q))*val
@njit(cache=False,parallel=True)
def integrals_raw(x,Z,A,L,expn,W,ns,screen,omega=-1.):
 n=len(A);pairs=n*(n+1)//2;maxp=expn.shape[1]**2
 ps=np.zeros((pairs,maxp)); P=np.zeros((pairs,maxp,3));ix=np.zeros((pairs,maxp,12,3),np.int64);ws=np.zeros((pairs,maxp,12));nn=np.zeros((pairs,maxp),np.int64);counts=np.zeros(pairs,np.int64);ij=np.zeros((pairs,2),np.int64)
 S=np.zeros((n,n));h=np.zeros((n,n));eri=np.zeros((n,n,n,n));k=0
 for i in range(n):
  for j in range(i+1):
   ij[k,0]=i;ij[k,1]=j;v=0.;s=0.;m=0
   for a in range(ns[i]):
    for b in range(ns[j]):
     aa=expn[i,a];bb=expn[j,b];wi=W[i,a]*W[j,b];p=aa+bb;center=(aa*x[A[i]]+bb*x[A[j]])/p;I,w=coeffs(aa,bb,L[i],L[j],x[A[i]],x[A[j]]);w*=wi
     ps[k,m]=p;P[k,m]=center;nn[k,m]=len(w);ix[k,m,:len(w)]=I;ws[k,m,:len(w)]=w
     s+=wi*overlap(aa,bb,L[i],L[j],x[A[i]],x[A[j]]);v+=wi*kinetic(aa,bb,L[i],L[j],x[A[i]],x[A[j]])
     for c in range(len(x)):v+=Z[c]*nuclear(p,center,I,w,x[c])
     m+=1
   S[i,j]=S[j,i]=s;h[i,j]=h[j,i]=v;counts[k]=m;k+=1
 bound=np.zeros(pairs)
 for k in prange(pairs):
  v=0.
  for m in range(counts[k]):
   for o in range(counts[k]):
    nk=nn[k,m];nl=nn[k,o];v+=coulomb(ps[k,m],P[k,m],ix[k,m,:nk],ws[k,m,:nk],ps[k,o],P[k,o],ix[k,o,:nl],ws[k,o,:nl],omega)
  bound[k]=sqrt(max(0.,v))
 for k in prange(pairs):
  i,j=ij[k]
  for l in range(k+1):
   a,b=ij[l];v=0.
   if bound[k]*bound[l]<screen:continue
   for m in range(counts[k]):
    for o in range(counts[l]):
     nk=nn[k,m];nl=nn[l,o];v+=coulomb(ps[k,m],P[k,m],ix[k,m,:nk],ws[k,m,:nk],ps[l,o],P[l,o],ix[l,o,:nl],ws[l,o,:nl],omega)
   eri[i,j,a,b]=eri[j,i,a,b]=eri[i,j,b,a]=eri[j,i,b,a]=eri[a,b,i,j]=eri[b,a,i,j]=eri[a,b,j,i]=eri[b,a,j,i]=v
 return S,h,eri
