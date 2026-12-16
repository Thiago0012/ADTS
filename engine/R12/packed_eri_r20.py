"""R19 native Cholesky: shared primitive records, unchanged residual criterion.
Legacy path retained for angular momenta outside the tested s/p/d domain.
"""
import numpy as np
import tempfile,pathlib,time
from math import sqrt
from numba import njit,prange
from gaussian import overlap,kinetic,coeffs,nuclear
from packed_eri_r12 import Factors as LegacyFactors,decompose as legacy_decompose
from eri_kernel_r19 import records,record_bytes,column
from adjoint_r12 import emit

@njit(cache=False,parallel=True)
def one_electron(x,z,A,L,ex,w,ns,ij):
    n=len(A);S=np.zeros((n,n));h=np.zeros((n,n))
    for k in prange(len(ij)):
        i,j=ij[k];s=0.;v=0.;ra=x[A[i]];rb=x[A[j]]
        for a in range(ns[i]):
            for b in range(ns[j]):
                aa=ex[i,a];bb=ex[j,b];wi=w[i,a]*w[j,b];p=aa+bb;cen=(aa*ra+bb*rb)/p;I,ww=coeffs(aa,bb,L[i],L[j],ra,rb);ww*=wi
                s+=wi*overlap(aa,bb,L[i],L[j],ra,rb);v+=wi*kinetic(aa,bb,L[i],L[j],ra,rb)
                for c in range(len(x)):v+=z[c]*nuclear(p,cen,I,ww,x[c])
        S[i,j]=S[j,i]=s;h[i,j]=h[j,i]=v
    return S,h

class Factors(LegacyFactors):
    def close(self):
        self.records=None
        super().close()
    def jk(self,P,exchange=True):
        D=P.sum(0);i,j=self.ij.T;d=D[i,j]*(1+(i!=j));J=np.zeros(len(i));K=np.zeros_like(P)
        # Reuse exchange exactly only when the two spin densities are identical.
        same=np.array_equal(P[0],P[1]);nspin=1 if same else 2
        for B in self.blocks:
            J+=B.T@(B@d)
            if exchange:
                for b in B:
                    a=np.empty((self.n,self.n));a[i,j]=a[j,i]=b
                    for k in range(nspin):K[k]+=a@P[k]@a
        if same:K[1]=K[0]
        M=np.empty_like(D);M[i,j]=M[j,i]=J
        return M,K

def decompose(x,z,b,res,tol=1e-8,fast=False,fixed_pivots=None,*,column_fn=column,kernel_name="hermite_convolution_r19"):
    if fast:raise ValueError('Unvalidated fast approximation not supported')
    if np.max(b[1].sum(1))>2:
        if fixed_pivots is not None:raise ValueError("Fixed pivots only supported for s/p/d")
        return legacy_decompose(x,z,b,res,tol,fast)
    n=len(b[0]);i,j=np.tril_indices(n);ij=np.column_stack([i,j]);N=len(i);m=int(np.sum(b[-1][i]*b[-1][j]));nt=int(np.max(np.prod(b[1][i]+b[1][j]+1,axis=1)));buf=record_bytes(b,ij);base=buf+8*n*n*40+N*8*12;res.check(base,'R19 shared Hermite pair records')
    emit(res,'ERI_PAIR_PREPARATION',pairs=N,primitive_pairs=m,kernel=kernel_name)
    S,h=one_electron(x,z,*b,ij);rec=records(x,b,ij,res)
    emit(res,'ERI_PAIR_COMPLETE',record_bytes=buf)
    emit(res,'CHOLESKY_DIAGONAL');d=column_fn(-1,*rec);blocks=[];pivots=[];rank=0;size=min(32,N);tmp=tempfile.TemporaryDirectory(dir=res.scratch,prefix='adts_L_');last=time.monotonic()
    try:
        if fixed_pivots is not None:
            if not fixed_pivots or len(set(fixed_pivots))!=len(fixed_pivots) or any(type(v)!=int or not 0<=v<N for v in fixed_pivots):raise ValueError('Invalid fixed pivot sequence')
        if np.min(d)<-1e-10:raise RuntimeError('Negative ERI diagonal')
        for k in range(N if fixed_pivots is None else len(fixed_pivots)):
            p=int(np.argmax(d)) if fixed_pivots is None else fixed_pivots[k];pivot=d[p]
            if fixed_pivots is None and pivot<=tol:break
            if not np.isfinite(pivot) or pivot<=max(1e-14, tol*1e-5):raise RuntimeError('Fixed pivot lost numerical rank; choose a new common representation and recompute the complete stencil')
            if k%size==0:
                cap=min(size,N-k);res.check(base+3*cap*N*8,'Incremental Cholesky work blocks');res.disk(cap*N*8);blocks.append(np.memmap(pathlib.Path(tmp.name)/f'factor_{k:06}.bin',mode='w+',shape=(cap,N),dtype='float64'))
            v=column_fn(p,*rec)
            for a,B in enumerate(blocks):
                used=len(B) if a<len(blocks)-1 else k%size
                if used:v-=B[:used,p]@B[:used]
            if abs(v[p]-pivot)>max(1e-8,1e-6*pivot):raise RuntimeError('Cholesky pivot mismatch')
            pivots.append(p);row=v/sqrt(pivot);blocks[-1][k%size]=row;d-=row*row;d[p]=0.;rank=k+1
            if np.min(d)<-1e-7:raise RuntimeError('Non-PSD residual')
            if k==0 or time.monotonic()-last>=15:
                emit(res,'CHOLESKY_PROGRESS',rank=rank,max_residual=float(np.max(d)),target=tol);last=time.monotonic()
        if np.max(d)>tol:raise RuntimeError(f"Cholesky residual {np.max(d):.3e} exceeds {tol:.3e}; fixed-pivot stencil must be recomputed with a common adequate representation" if fixed_pivots is not None else "Cholesky not converged")
        if rank:blocks[-1]=blocks[-1][:((rank-1)%size)+1]
        f=Factors(blocks,ij,n,rank);f.pivots=pivots;f.tmp=tmp;f.records=rec;f.record_memory=buf
        emit(res,'CHOLESKY_COMPLETE',rank=rank,max_residual=float(np.max(d)),factor_bytes=8*N*rank)
        return S,h,f,dict(pivots=pivots,rank=rank,npair=N,primitive_pairs=m,max_residual=float(np.max(d)),tolerance=tol,pair_buffer_bytes=buf,hermite_max_terms=nt,factor_bytes=8*N*rank,kernel=kernel_name,pivot_policy='fixed' if fixed_pivots is not None else 'adaptive')
    except BaseException:
        for block in blocks:block._mmap.close()
        tmp.cleanup();raise
