"""Exact atom-centered Becke/AO block construction, independent point tasks."""
import math
import numpy as np
from numba import njit, prange

@njit(cache=False,parallel=True)
def prepare_points(p,raw_weights,x,R,owner,A,L,ex,co,ns):
    n=len(A);nat=len(x);w=np.empty(len(p));ao=np.empty((len(p),n));dao=np.empty((3,len(p),n))
    for k in prange(len(p)):
        d=np.empty(nat);logs=np.zeros(nat)
        for i in range(nat):
            d[i]=math.sqrt((p[k,0]-x[i,0])**2+(p[k,1]-x[i,1])**2+(p[k,2]-x[i,2])**2)
        for i in range(nat):
            for j in range(i):
                mu=min(1.,max(-1.,(d[i]-d[j])/R[i,j]))
                for _ in range(3):mu=1.5*mu-.5*mu**3
                fi=max(0.,min(1.,(1.-mu)*.5));fj=max(0.,min(1.,(1.+mu)*.5))
                logs[i]+=math.log(fi) if fi>0 else -np.inf
                logs[j]+=math.log(fj) if fj>0 else -np.inf
        m=np.max(logs);denom=0.
        for i in range(nat):denom+=math.exp(logs[i]-m)
        w[k]=raw_weights[k]*math.exp(logs[owner]-m)/denom
        for i in range(n):
            q0=p[k,0]-x[A[i],0];q1=p[k,1]-x[A[i],1];q2=p[k,2]-x[A[i],2];rr=q0*q0+q1*q1+q2*q2
            l0,l1,l2=L[i];r=0.;rd=0.
            for a in range(ns[i]):
                v=math.exp(-rr*ex[i,a])*co[i,a];r+=v;rd+=v*ex[i,a]
            p0=q0**l0;p1=q1**l1;p2=q2**l2;poly=p0*p1*p2
            ao[k,i]=r*poly
            dao[0,k,i]=-2*q0*rd*poly+(r*l0*q0**(l0-1)*p1*p2 if l0 else 0.)
            dao[1,k,i]=-2*q1*rd*poly+(r*l1*q1**(l1-1)*p0*p2 if l1 else 0.)
            dao[2,k,i]=-2*q2*rd*poly+(r*l2*q2**(l2-1)*p0*p1 if l2 else 0.)
    return w,ao,dao

@njit(cache=False,parallel=True)
def prepare_ao_hessian(p,x,A,L,ex,co,ns):
    """All AO values, first and second spatial derivatives. Independent points."""
    n=len(A);V=np.empty((len(p),n));G=np.empty((len(p),3,n));H=np.empty((len(p),3,3,n))
    for k in prange(len(p)):
        q=np.empty(3);powers=np.empty((3,3));pk=np.empty(3)
        for i in range(n):
            rr=0.
            for j in range(3):
                q[j]=p[k,j]-x[A[i],j];rr+=q[j]*q[j];l=L[i,j]
                powers[j,0]=q[j]**l
                powers[j,1]=l*q[j]**(l-1) if l>0 else 0.
                powers[j,2]=l*(l-1)*q[j]**(l-2) if l>1 else 0.
            r=0.;r1=0.;r2=0.
            for a in range(ns[i]):
                aa=ex[i,a];v=math.exp(-rr*aa)*co[i,a];r+=v;r1+=v*aa;r2+=v*aa*aa
            poly=powers[0,0]*powers[1,0]*powers[2,0];V[k,i]=r*poly
            for j in range(3):
                pj=1.
                for c in range(3):pj*=powers[c,1 if c==j else 0]
                pk[j]=pj;G[k,j,i]=r*pj-2*q[j]*r1*poly
            for j in range(3):
                for l in range(3):
                    pjl=1.
                    for c in range(3):pjl*=powers[c,int(c==j)+int(c==l)]
                    H[k,j,l,i]=r*pjl-2*r1*(q[j]*pk[l]+q[l]*pk[j]+(1. if j==l else 0.)*poly)+4*q[j]*q[l]*r2*poly
    return V,G,H
