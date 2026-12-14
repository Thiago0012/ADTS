"""Fixed-pivot inner-projection derivative, algebraically equivalent on symmetric ERIs.
Experimental alternative to reverse elimination. Does not differentiate pivot selection.
"""
import numpy as np
from scipy.linalg import solve_triangular
from adjoint_r12 import emit,reverse_blocks

def inner_projection(blocks,pivots,G,chunk=256,res=None):
    r=len(pivots);n=G.shape[1];p=np.asarray(pivots,dtype=int)
    if G.shape[0]!=r or sum(map(len,blocks))!=r or len(set(pivots))!=r:raise ValueError('Adjoint shape or pivots invalid')
    if r==0:return G
    # R=L[:,p], W=R.T@R, C^T=R.T@L. G initially dE/dL=2 L dE/dM.
    # Work includes 3 dense r*r buffers plus column tiles (conservative).
    need=8*(5*r*r+5*r*min(chunk,n))
    if res is not None:res.check(need,'Inner-projection adjoint work')
    R=np.vstack([b[:,p] for b in blocks]);lower=float(np.max(abs(np.tril(R,-1))))
    if lower>1e-9 or np.min(np.diag(R))<=0:raise ValueError('Invalid triangular pivot factor')
    R=np.triu(R);Wbar=np.zeros((r,r))
    for i in range(0,n,chunk):
        j=min(i+chunk,n);L=np.vstack([b[:,i:j] for b in blocks]);K=solve_triangular(R,L,lower=False);U=solve_triangular(R,np.asarray(G[:,i:j]),lower=False)
        Wbar-=.5*(U@K.T);G[:,i:j]=U
    Wbar=(Wbar+Wbar.T)*.5
    # W is a submatrix of the same ERI matrix: add its symmetric derivative.
    G[:,p]+=Wbar
    if not np.isfinite(G).all():raise RuntimeError('Nonfinite inner-projection adjoint')
    if res is not None:emit(res,'CHOLESKY_INNER_PROJECTION',rank=r,pairs=n,work_bytes=need,lower_error=lower)
    return G

def initial_adjoint(factors,P,ax,G,res=None):
    i,j=factors.ij.T;D=P.sum(0);w=1+(i!=j);k=0;same=np.array_equal(P[0],P[1])
    for block in factors.blocks:
        for l in block:
            B=np.empty_like(D);B[i,j]=B[j,i]=l
            exchange=2*(P[0]@B@P[0]) if same else P[0]@B@P[0]+P[1]@B@P[1]
            W=np.sum(D*B)*D-ax*exchange;G[k]=w*W[i,j];k+=1
    if res is not None:emit(res,'CHOLESKY_ADJOINT_INITIALIZED',rows=k)
    return G
