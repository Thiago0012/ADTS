"""Shared Hermite intermediates for native s/p/d Coulomb ERIs and gradients.
Atomic units. No extra screening; no change to the Cholesky threshold.
"""
import numpy as np
from math import pi,sqrt
from numba import njit,prange
from gaussian_r5 import herm,boysvec,R

@njit(cache=False,parallel=True)
def prepare_pairs(x,A,L,ex,co,ns,ij,off):
    m=off[-1];p=np.empty(m);cent=np.empty((m,3));degrees=np.empty((len(ij),3),np.int64)
    c=np.zeros((m,3,3,6));w=np.empty(m)
    for k in prange(len(ij)):
        i,j=ij[k];ra=x[A[i]];rb=x[A[j]];degrees[k]=L[i]+L[j];u=off[k]
        for a in range(ns[i]):
            for b in range(ns[j]):
                aa=ex[i,a];bb=ex[j,b];p[u]=aa+bb;cent[u]=(aa*ra+bb*rb)/p[u];w[u]=co[i,a]*co[j,b]
                for ax in range(3):
                    l=L[i,ax];n=L[j,ax];degree=l+n
                    h=herm(aa,bb,l,n,ra[ax],rb[ax]);ha=herm(aa,bb,l+1,n,ra[ax],rb[ax]);hb=herm(aa,bb,l,n+1,ra[ax],rb[ax])
                    for t in range(degree+1):c[u,ax,0,t]=h[t]
                    for t in range(degree+2):
                        c[u,ax,1,t]=2*aa*ha[t];c[u,ax,2,t]=2*bb*hb[t]
                    if l:
                        low=herm(aa,bb,l-1,n,ra[ax],rb[ax])
                        for t in range(degree):c[u,ax,1,t]-=l*low[t]
                    if n:
                        low=herm(aa,bb,l,n-1,ra[ax],rb[ax])
                        for t in range(degree):c[u,ax,2,t]-=n*low[t]
                u+=1
    return p,cent,degrees,c,w

@njit(cache=False)
def primitive(p,P,n,c,q,Q,m,d,deriv):
    nx,ny,nz=n+m;order=nx+ny+nz+int(deriv);rho=p*q/(p+q);delta=P-Q
    f=boysvec(rho*np.dot(delta,delta),order)
    for t in range(order+1):f[t]*=(-2*rho)**t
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

@njit(cache=False,parallel=True)
def column(index,off,p,cent,degree,c,w):
    out=np.zeros(len(off)-1)
    for k in prange(len(out)):
        l=np.int64(index) if index>=0 else np.int64(k);val=0.
        for u in range(off[k],off[k+1]):
            for v in range(off[l],off[l+1]):
                e,_=primitive(p[u],cent[u],degree[k],c[u],p[v],cent[v],degree[l],c[v],False)
                val+=w[u]*w[v]*e
        out[k]=val
    return out

@njit(cache=False,parallel=True)
def two_body(natom,A,ij,pivots,U,off,p,cent,degree,c,w):
    gs=np.zeros((len(pivots),natom,3))
    for pp in prange(len(pivots)):
        l=pivots[pp];k0,k1=ij[l];a2=A[k0];a3=A[k1]
        for k in range(len(ij)):
            i,j=ij[k];a0=A[i];a1=A[j];wt=U[pp,k]
            if wt==0 or (a0==a3 and a1==a3 and a2==a3):continue
            for u in range(off[k],off[k+1]):
                for v in range(off[l],off[l+1]):
                    _,g=primitive(p[u],cent[u],degree[k],c[u],p[v],cent[v],degree[l],c[v],True)
                    scale=wt*w[u]*w[v]
                    for s in range(3):
                        a=a0 if s==0 else a1 if s==1 else a2
                        if a!=a3:
                            for ax in range(3):
                                z=scale*g[s,ax];gs[pp,a,ax]+=z;gs[pp,a3,ax]-=z
    return gs

def record_bytes(b,ij):
    i,j=ij.T;return int(np.sum(b[-1][i]*b[-1][j]))*8*59+len(ij)*32+8

def records(x,b,ij,res=None):
    if np.max(b[1].sum(1))>2:raise ValueError('R19 Hermite kernel limited to s/p/d')
    i,j=ij.T;off=np.r_[0,np.cumsum(b[-1][i]*b[-1][j])]
    if res is not None:res.check(record_bytes(b,ij),'R19 derivative Hermite pair records')
    return (off,*prepare_pairs(x,*b,ij,off))
