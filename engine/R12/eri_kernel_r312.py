"""R31.2 candidate: shared Boys recurrence for native s/p/d Coulomb ERIs.
Atomic units. No extra screening; no change to the Cholesky threshold.
"""
import numpy as np
from math import pi,sqrt,exp,erf
from numba import njit,prange
from gaussian_r5 import herm,R

# Positive downward Boys recurrence for the moderate-T branch.
# Same highest-order series and large-T branch as R19, no screening.
@njit(cache=False)
def boys_into(T,n,f):
    et=exp(-T)
    if T>20:
        f[0]=.5*sqrt(pi/T)*erf(sqrt(T))
        for m in range(n):f[m+1]=((2*m+1)*f[m]-et)/(2*T)
    else:
        s=1.;term=1.
        for k in range(1,150):
            term*=T/(n+k+.5);s+=term
            if term<1e-16*s:break
        f[n]=et*s/(2*n+1)
        for m in range(n-1,-1,-1):f[m]=(2*T*f[m+1]+et)/(2*m+1)

@njit(cache=False)
def boysvec(T,n):
    f=np.empty(n+1)
    boys_into(T,n,f)
    return f

from eri_kernel_r19 import records,record_bytes

@njit(cache=False)
def primitive_into(p,P,n,c,q,Q,m,d,deriv,f,delta,conv,g):
    nx=n[0]+m[0];ny=n[1]+m[1];nz=n[2]+m[2];order=nx+ny+nz+int(deriv);rho=p*q/(p+q)
    for ax in range(3):delta[ax]=P[ax]-Q[ax]
    boys_into(rho*np.dot(delta,delta),order,f)
    for t in range(order+1):f[t]*=(-2*rho)**t
    for ax in range(3):
        for ch in range(4):
            for t in range(10):conv[ax,ch,t]=0.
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
    for s in range(3):
        for ax in range(3):g[s,ax]=0.
    val=0.;scale=2*pi**2.5/(p*q*sqrt(p+q))
    for i in range(nx+1+int(deriv)):
        for j in range(ny+1+int(deriv)):
            for k in range(nz+1+int(deriv)):
                if int(i>nx)+int(j>ny)+int(k>nz)>1:continue
                a=conv[0,0,i];b=conv[1,0,j];cc=conv[2,0,k]
                # Only prune algebraic zeros, never small nonzero coefficients.
                zeros=int(a==0.)+int(b==0.)+int(cc==0.)
                if zeros>int(deriv):continue
                r=scale*R(i,j,k,0,delta,f)
                if i<=nx and j<=ny and k<=nz:val+=r*a*b*cc
                if deriv:
                    for s in range(3):
                        if j<=ny and k<=nz:g[s,0]+=r*conv[0,s+1,i]*b*cc
                        if i<=nx and k<=nz:g[s,1]+=r*a*conv[1,s+1,j]*cc
                        if i<=nx and j<=ny:g[s,2]+=r*a*b*conv[2,s+1,k]
    return val

@njit(cache=False)
def primitive(p,P,n,c,q,Q,m,d,deriv):
    g=np.empty((3,3));v=primitive_into(p,P,n,c,q,Q,m,d,deriv,np.empty(10),np.empty(3),np.empty((3,4,10)),g)
    return v,g

@njit(cache=False,parallel=True)
def column(index,off,p,cent,degree,c,w):
    out=np.zeros(len(off)-1)
    for k in prange(len(out)):
        l=np.int64(index) if index>=0 else np.int64(k);val=0.
        f=np.empty(10);delta=np.empty(3);conv=np.empty((3,4,10));g=np.empty((3,3))
        for u in range(off[k],off[k+1]):
            for v in range(off[l],off[l+1]):
                e=primitive_into(p[u],cent[u],degree[k],c[u],p[v],cent[v],degree[l],c[v],False,f,delta,conv,g)
                val+=w[u]*w[v]*e
        out[k]=val
    return out

