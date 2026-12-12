"""Cartesian high-angular-momentum integrals. Same Hermite recurrence as historical motor.
The finite Boys order is determined from the actual polynomial, not a fixed d-shell cap.
"""
import numpy as np
from math import pi,sqrt
from numba import njit
from gaussian import boysvec,R
@njit(cache=False)
def nuclear_general(p,P,I,w,C):
 D=P-C;nmax=I[-1,0]+I[-1,1]+I[-1,2];f=boysvec(p*np.dot(D,D),nmax)
 for n in range(nmax+1):f[n]*=(-2*p)**n
 v=0.
 for i in range(len(w)):
  if w[i]!=0:v+=w[i]*R(I[i,0],I[i,1],I[i,2],0,D,f)
 return -2*pi/p*v
@njit(cache=False)
def coulomb_general(p,P,I,w,q,Q,J,z):
 a=p*q/(p+q);D=P-Q;nmax=np.sum(I[-1])+np.sum(J[-1]);f=boysvec(a*np.dot(D,D),nmax)
 for n in range(nmax+1):f[n]*=(-2*a)**n
 v=0.
 for i in range(len(w)):
  if w[i]==0:continue
  for j in range(len(z)):
   if z[j]==0:continue
   t,u,s=I[i]+J[j];v+=w[i]*z[j]*(-1.)**(J[j,0]+J[j,1]+J[j,2])*R(t,u,s,0,D,f)
 return 2*pi**2.5/(p*q*sqrt(p+q))*v
