"""Compact contracted pair buffers and incremental pivoted Cholesky.
Same Coulomb integrals as R5; stores actual primitive counts, not maximum per pair.
"""
import numpy as np
import tempfile, pathlib, time
from adjoint_r12 import emit
from math import pi,sqrt
from numba import njit,prange
from gaussian import overlap,kinetic,coeffs,nuclear,coulomb
from gaussian_general_r7 import nuclear_general,coulomb_general
@njit(cache=False)
def prepare(x,z,A,L,ex,w,ns,ij,off,ps,P,ix,ws,nn):
    n=len(A);S=np.zeros((n,n));h=np.zeros((n,n))
    for k in range(len(ij)):
        i,j=ij[k];m=off[k];s=0.;v=0.
        for a in range(ns[i]):
            for b in range(ns[j]):
                aa=ex[i,a];bb=ex[j,b];wi=w[i,a]*w[j,b];p=aa+bb;cen=(aa*x[A[i]]+bb*x[A[j]])/p;I,ww=coeffs(aa,bb,L[i],L[j],x[A[i]],x[A[j]]);ww*=wi
                ps[m]=p;P[m]=cen;nn[m]=len(ww);ix[m,:len(ww)]=I;ws[m,:len(ww)]=ww;m+=1
                s+=wi*overlap(aa,bb,L[i],L[j],x[A[i]],x[A[j]]);v+=wi*kinetic(aa,bb,L[i],L[j],x[A[i]],x[A[j]])
                for c in range(len(x)):
                    if np.sum(L[i])+np.sum(L[j])<=4:v+=z[c]*nuclear(p,cen,I,ww,x[c])
                    else:v+=z[c]*nuclear_general(p,cen,I,ww,x[c])
        S[i,j]=S[j,i]=s;h[i,j]=h[j,i]=v
    return S,h
@njit(cache=False)
def pair(k,l,off,ps,P,ix,ws,nn):
    v=0.
    for m in range(off[k],off[k+1]):
        for o in range(off[l],off[l+1]):
            I=ix[m,:nn[m]];J=ix[o,:nn[o]]
            if np.sum(I[-1])+np.sum(J[-1])<=8:v+=coulomb(ps[m],P[m],I,ws[m,:nn[m]],ps[o],P[o],J,ws[o,:nn[o]])
            else:v+=coulomb_general(ps[m],P[m],I,ws[m,:nn[m]],ps[o],P[o],J,ws[o,:nn[o]])
    return v
@njit(cache=False,parallel=True)
def col(p,off,ps,P,ix,ws,nn):
    v=np.empty(len(off)-1)
    for k in prange(len(v)):
        a=np.int64(k);b=np.int64(p) if p>=0 else a;v[k]=pair(a,b,off,ps,P,ix,ws,nn)
    return v
class Factors:
    def __init__(self,blocks,ij,n,rank):self.blocks=blocks;self.ij=ij;self.n=n;self.rank=rank
    def close(self):
        for b in self.blocks:
            if isinstance(b,np.memmap): b._mmap.close()
        self.blocks=[]
        if hasattr(self,"tmp"):self.tmp.cleanup()
    def jk(self,P,exchange=True):
        D=P.sum(0);i,j=self.ij.T;d=D[i,j]*(1+(i!=j));J=np.zeros(len(i));K=np.zeros_like(P)
        for B in self.blocks:
            J+=B.T@(B@d)
            if exchange:
                for b in B:
                    a=np.empty((self.n,self.n));a[i,j]=a[j,i]=b
                    for k in range(2):K[k]+=a@P[k]@a
        M=np.empty_like(D);M[i,j]=M[j,i]=J
        return M,K

def decompose(x,z,b,res,tol=1e-8,fast=False):
    n=len(b[0]);i,j=np.tril_indices(n);ij=np.column_stack([i,j]);N=len(i);off=np.r_[0,np.cumsum(b[-1][i]*b[-1][j])];m=int(off[-1]);nt=int(np.max(np.prod(b[1][i]+b[1][j]+1,axis=1)));buf=m*(40+32*nt);base=buf+8*n*n*40+N*8*12;res.check(base,'Compact ERI pair buffers')
    ps=np.empty(m);P=np.empty((m,3));ix=np.zeros((m,nt,3),np.int64);ws=np.zeros((m,nt));nn=np.empty(m,np.int64);args=(off,ps,P,ix,ws,nn)
    emit(res,"ERI_PAIR_PREPARATION",pairs=N,primitive_pairs=m)
    S,h=prepare(x,z,*b,ij,*args);
    emit(res,"ERI_PAIR_COMPLETE")
    if fast:raise ValueError('Specialized ERI acceleration remains experimental')
    column=col
    emit(res,"CHOLESKY_DIAGONAL")
    d=column(-1,*args);blocks=[];pivots=[];rank=0;size=min(32,N);tmp=tempfile.TemporaryDirectory(dir=res.scratch,prefix="adts_L_");last=time.monotonic()
    if np.min(d)<-1e-10:raise RuntimeError('Negative ERI diagonal')
    for k in range(N):
        p=int(np.argmax(d));pivot=d[p]
        if pivot<=tol:break
        if k%size==0:
            cap=min(size,N-k);res.check(base+3*cap*N*8,'Incremental Cholesky work blocks');res.disk(cap*N*8);blocks.append(np.memmap(pathlib.Path(tmp.name)/f'factor_{k:06}.bin',mode='w+',shape=(cap,N),dtype='float64'))
        v=column(p,*args)
        for a,B in enumerate(blocks):
            used=len(B) if a<len(blocks)-1 else k%size
            if used:v-=B[:used,p]@B[:used]
        if abs(v[p]-pivot)>max(1e-8,1e-6*pivot):raise RuntimeError('Cholesky pivot mismatch')
        pivots.append(p);row=v/sqrt(pivot);blocks[-1][k%size]=row;d-=row*row;d[p]=0.;rank=k+1
        if np.min(d)<-1e-7:raise RuntimeError('Non-PSD residual')
        if k==0 or time.monotonic()-last>=15:
            emit(res,'CHOLESKY_PROGRESS',rank=rank,max_residual=float(np.max(d)),target=tol);last=time.monotonic()
    if np.max(d)>tol:raise RuntimeError('Cholesky not converged')
    if rank:blocks[-1]=blocks[-1][:((rank-1)%size)+1]
    f=Factors(blocks,ij,n,rank);f.pivots=pivots;f.tmp=tmp
    emit(res,"CHOLESKY_COMPLETE",rank=rank,max_residual=float(np.max(d)),factor_bytes=8*N*rank)
    return S,h,f,dict(pivots=pivots,rank=rank,npair=N,primitive_pairs=m,max_residual=float(np.max(d)),tolerance=tol,pair_buffer_bytes=buf,hermite_max_terms=nt,factor_bytes=8*N*rank)
