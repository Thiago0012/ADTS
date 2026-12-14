"""Native ADTS-SOLV electronic gradient. Atomic units, s/p/d Cartesian AOs.
Same Gaussian potential and screening as R14; independent surface reductions.
"""
import numpy as np
from numba import njit, prange
from gaussian_r5 import herm, boysvec, R
from math import pi, sqrt

@njit(cache=False)
def prepare(x,A,L,ex,co,ns,D):
    count=0
    for i in range(len(A)):
        for j in range(i+1): count+=ns[i]*ns[j]
    atoms=np.empty((count,2),np.int64); degrees=np.empty((count,3),np.int64)
    pp=np.empty(count); centers=np.empty((count,3)); weights=np.empty(count)
    coeff=np.zeros((count,3,3,6)); k=0
    for i in range(len(A)):
        for j in range(i+1):
            for a in range(ns[i]):
                for b in range(ns[j]):
                    aa=ex[i,a]; bb=ex[j,b]; ra=x[A[i]]; rb=x[A[j]]; p=aa+bb
                    atoms[k,0]=A[i]; atoms[k,1]=A[j]; pp[k]=p; centers[k]=(aa*ra+bb*rb)/p
                    weights[k]=D[i,j]*(1 if i==j else 2)
                    # Keep the original density screening before multiplying contraction coefficients.
                    for ax in range(3):
                        l=L[i,ax]; m=L[j,ax]; n=l+m; degrees[k,ax]=n
                        h=herm(aa,bb,l,m,ra[ax],rb[ax]); ha=herm(aa,bb,l+1,m,ra[ax],rb[ax]); hb=herm(aa,bb,l,m+1,ra[ax],rb[ax])
                        for t in range(n+1): coeff[k,ax,0,t]=h[t]
                        for t in range(n+2):
                            coeff[k,ax,1,t]=2*aa*ha[t]; coeff[k,ax,2,t]=2*bb*hb[t]
                        if l:
                            low=herm(aa,bb,l-1,m,ra[ax],rb[ax])
                            for t in range(n): coeff[k,ax,1,t]-=l*low[t]
                        if m:
                            low=herm(aa,bb,l,m-1,ra[ax],rb[ax])
                            for t in range(n): coeff[k,ax,2,t]-=m*low[t]
                    k+=1
    # Store contractions separately so the original screening condition is unchanged.
    contraction=np.empty(count); k=0
    for i in range(len(A)):
        for j in range(i+1):
            for a in range(ns[i]):
                for b in range(ns[j]):
                    contraction[k]=co[i,a]*co[j,b]; k+=1
    return atoms,degrees,pp,centers,weights,contraction,coeff

@njit(cache=False,parallel=True)
def surface_gradient(natoms,p,s,owner,q,atoms,degree,pp,centers,weights,contraction,c):
    out=np.zeros((len(p),natoms,3))
    for k in prange(len(p)):
        o=owner[k]; beta=1/(2*s[k]*s[k]); delta=np.empty(3)
        for j in range(len(pp)):
            ia=atoms[j,0]; ib=atoms[j,1]
            if ia==o and ib==o: continue
            w=q[k]*weights[j]
            if abs(w)<1e-20: continue
            a=pp[j]*beta/(pp[j]+beta)
            for ax in range(3): delta[ax]=centers[j,ax]-p[k,ax]
            nx=degree[j,0]; ny=degree[j,1]; nz=degree[j,2]; order=nx+ny+nz+1
            f=boysvec(a*np.dot(delta,delta),order)
            for m in range(order+1): f[m]*=(-2*a)**m
            scale=-2*pi/pp[j]*sqrt(beta/(pp[j]+beta))*w*contraction[j]
            # Each Hermite Coulomb integral is reused for all six center derivatives.
            for t in range(nx+2):
                for u in range(ny+2):
                    for v in range(nz+2):
                        if int(t>nx)+int(u>ny)+int(v>nz)>1: continue
                        rv=scale*R(t,u,v,0,delta,f)
                        if u<=ny and v<=nz:
                            z=rv*c[j,1,0,u]*c[j,2,0,v]
                            if ia!=o:
                                g=z*c[j,0,1,t]; out[k,ia,0]+=g; out[k,o,0]-=g
                            if ib!=o:
                                g=z*c[j,0,2,t]; out[k,ib,0]+=g; out[k,o,0]-=g
                        if t<=nx and v<=nz:
                            z=rv*c[j,0,0,t]*c[j,2,0,v]
                            if ia!=o:
                                g=z*c[j,1,1,u]; out[k,ia,1]+=g; out[k,o,1]-=g
                            if ib!=o:
                                g=z*c[j,1,2,u]; out[k,ib,1]+=g; out[k,o,1]-=g
                        if t<=nx and u<=ny:
                            z=rv*c[j,0,0,t]*c[j,1,0,u]
                            if ia!=o:
                                g=z*c[j,2,1,v]; out[k,ia,2]+=g; out[k,o,2]-=g
                            if ib!=o:
                                g=z*c[j,2,2,v]; out[k,ib,2]+=g; out[k,o,2]-=g
    return out

def electron_gradient(x,A,L,ex,co,ns,p,s,owner,q,D,block=128,res=None,progress=None):
    if np.any(L.sum(axis=1)>2): raise ValueError('ADTS-SOLV R15 supports s/p/d Cartesian shells')
    if block<1: raise ValueError('Invalid solvent block size')
    n=int(sum(int(ns[i])*int(ns[j]) for i in range(len(ns)) for j in range(i+1)))
    # Include primitive records, per-point gradients, and conservative workspace overhead.
    if res is not None: res.check(8*(n*70+min(block,len(p))*len(x)*3+len(x)*12),'ADTS-SOLV derivative workspace')
    records=prepare(x,A,L,ex,co,ns,D); G=np.zeros_like(x)
    for k in range(0,len(p),block):
        end=min(k+block,len(p)); part=surface_gradient(len(x),p[k:end],s[k:end],owner[k:end],q[k:end],*records)
        # Fixed order across thread counts and block sizes.
        for row in part: G+=row
        if progress is not None: progress(end,len(p))
    if not np.isfinite(G).all(): raise RuntimeError('Nonfinite solvent electronic gradient')
    return G
