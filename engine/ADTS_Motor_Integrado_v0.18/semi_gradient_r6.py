"""Variational derivative of the existing experimental CNDO-G energy."""
import numpy as np
from numba import njit
from math import pi,sqrt
from gaussian import overlap,boysvec
from engine import basis
from valence_r6 import scf_valence,PARAM,EV
@njit(cache=False)
def deriv(x,A,L,ex,w,ns,sidx,z,beta,P):
 D=P[0]+P[1];g=np.zeros_like(x);pop=np.zeros(len(x))
 for i in range(len(A)):pop[A[i]]+=D[i,i]
 for i in range(len(A)):
  for j in range(i):
   a,b=A[i],A[j]
   if a==b:continue
   c=-D[i,j]*(beta[a]+beta[b])/EV
   for k in range(ns[i]):
    for l in range(ns[j]):
     for d in range(3):
      M=L[i].copy();M[d]+=1
      v=2*ex[i,k]*overlap(ex[i,k],ex[j,l],M,L[j],x[a],x[b])
      if L[i,d]>0:
       M[d]-=2;v-=L[i,d]*overlap(ex[i,k],ex[j,l],M,L[j],x[a],x[b])
      v*=c*w[i,k]*w[j,l];g[a,d]+=v;g[b,d]-=v
 for a in range(len(x)):
  for b in range(a):
   coeff=pop[a]*pop[b]-pop[a]*z[b]-pop[b]*z[a]
   for i in range(len(A)):
    if A[i]!=a:continue
    for j in range(len(A)):
     if A[j]==b:coeff-=P[0,i,j]**2+P[1,i,j]**2
   i=sidx[a];j=sidx[b];dr=x[a]-x[b];r2=dr@dr;dg=0.
   for k in range(ns[i]):
    for l in range(ns[i]):
     p=ex[i,k]+ex[i,l]
     for m in range(ns[j]):
      for n in range(ns[j]):
       q=ex[j,m]+ex[j,n];alpha=p*q/(p+q);f1=boysvec(alpha*r2,1)[1]
       dg+=w[i,k]*w[i,l]*w[j,m]*w[j,n]*2*pi**2.5/(p*q*sqrt(p+q))*(-2*alpha*f1)
   v=(coeff*dg-z[a]*z[b]/r2**1.5)*dr;g[a]+=v;g[b]-=v
 return g

def gradient(els,x,charge=0,mult=1):
 x=np.asarray(x,float).reshape(-1,3);out,P=scf_valence(els,x,charge,mult,details=True);A,L,ex,w,ns=basis(tuple(els),'sto-3g');ids=[];sidx=[]
 for i,e in enumerate(els):
  a=np.where(A==i)[0];sidx.append(len(ids));ids.extend(a[-1:] if e=='H' else a[-4:])
 A,L,ex,w,ns=[a[ids] for a in (A,L,ex,w,ns)];z,_,_,beta=np.array([PARAM[e] for e in els]).T
 g=deriv(x,A,L,ex,w,ns,np.array(sidx),z,beta,P)
 if not np.isfinite(g).all():raise ValueError('Nonfinite derivative')
 return out,g
