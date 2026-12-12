"""Reverse fixed-pivot differentiation, using one disk-backed adjoint matrix.
No factor concatenation or full in-memory copy. Reverse sweep updates prior rows
in tiles. Same mathematical derivative as R9; pivot changes remain discrete.
"""
import numpy as np
import time

def emit(res,stage,**kw):
    if hasattr(res,'emit'):res.emit(stage,**kw)

def reverse_blocks(blocks,pivots,G,tile=16,res=None):
    offsets=np.r_[0,np.cumsum([len(b) for b in blocks])];n=int(offsets[-1]);last=time.monotonic()
    if G.shape[0]!=n or len(pivots)!=n:raise ValueError('Adjoint shape mismatch')
    for bi in range(len(blocks)-1,-1,-1):
        B=blocks[bi];start=int(offsets[bi])
        for i in range(len(B)-1,-1,-1):
            k=start+i;p=pivots[k];row=B[i];s=row[p];g=G[k].copy()
            if not np.isfinite(s) or s<=0:raise ValueError('Invalid pivot')
            u=g/s;u[p]-=np.dot(g,row)/(2*s*s)
            for bj in range(bi+1):
                L=blocks[bj];stop=i if bj==bi else len(L);base=int(offsets[bj])
                for j in range(0,stop,tile):
                    end=min(j+tile,stop);l=L[j:end];gg=G[base+j:base+end]
                    gg-=l[:,p,None]*u[None,:];gg[:,p]-=l@u
            G[k]=u
            if k==0 or time.monotonic()-last>=15:
                emit(res,'CHOLESKY_REVERSE',done=n-k,total=n);last=time.monotonic()
    return G

def energy_adjoint(factors,P,ax,G,res,tile=16):
    i,j=factors.ij.T;D=P.sum(0);w=1+(i!=j);k=0
    for block in factors.blocks:
        for l in block:
            B=np.empty_like(D);B[i,j]=B[j,i]=l
            W=np.sum(D*B)*D-ax*sum(p@B@p for p in P);G[k]=w*W[i,j];k+=1
    emit(res,'CHOLESKY_ADJOINT_INITIALIZED',rows=k)
    return reverse_blocks(factors.blocks,factors.pivots,G,tile,res)
