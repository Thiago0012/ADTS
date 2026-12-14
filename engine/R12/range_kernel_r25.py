"""R25 research only: long-range primitive s/p/d Hermite contraction, adapted from native R19.
Not wired to Cholesky, SCF or XC. Atomic units. omega=-1 internal full-kernel reference.
"""
import numpy as np
from numba import njit
from math import pi,sqrt
from gaussian_r5 import boysvec,R

@njit(cache=False)
def primitive_lr(p,P,n,c,q,Q,m,d,deriv,omega):
    nx,ny,nz=n+m;order=nx+ny+nz+int(deriv);rho=p*q/(p+q);delta=P-Q
    lam=omega/sqrt(omega*omega+rho) if omega>=0 else 1.
    rholr=rho*lam*lam
    f=boysvec(rholr*np.dot(delta,delta),order)
    for t in range(order+1):f[t]*=lam*(-2*rholr)**t
    conv=np.zeros((3,4,10))
    for ax in range(3):
        for i in range(n[ax]+1):
            for j in range(m[ax]+1):conv[ax,0,i+j]+=(1. if j%2==0 else -1.)*c[ax,0,i]*d[ax,0,j]
        if deriv:
            for i in range(n[ax]+2):
                for j in range(m[ax]+1):
                    z=(1. if j%2==0 else -1.)*d[ax,0,j]
                    conv[ax,1,i+j]+=c[ax,1,i]*z;conv[ax,2,i+j]+=c[ax,2,i]*z
            for i in range(n[ax]+1):
                for j in range(m[ax]+2):conv[ax,3,i+j]+=(1. if j%2==0 else -1.)*c[ax,0,i]*d[ax,1,j]
    g=np.zeros((3,3));val=0.;scale=2*pi**2.5/(p*q*sqrt(p+q))
    for i in range(nx+1+int(deriv)):
        for j in range(ny+1+int(deriv)):
            for k in range(nz+1+int(deriv)):
                if int(i>nx)+int(j>ny)+int(k>nz)>1:continue
                r=scale*R(i,j,k,0,delta,f);a=conv[0,0,i];b=conv[1,0,j];cc=conv[2,0,k]
                if i<=nx and j<=ny and k<=nz:val+=r*a*b*cc
                if deriv:
                    for s in range(3):
                        if j<=ny and k<=nz:g[s,0]+=r*conv[0,s+1,i]*b*cc
                        if i<=nx and k<=nz:g[s,1]+=r*a*conv[1,s+1,j]*cc
                        if i<=nx and j<=ny:g[s,2]+=r*a*b*conv[2,s+1,k]
    return val,g

