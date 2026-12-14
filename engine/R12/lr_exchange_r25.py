"""Native long-range exchange, bounded small-system reference implementation.
Full Coulomb remains R20 Cholesky. LR uses exact contracted packed pair matrix.
No claim of scaling to large systems. All units atomic.
"""
import numpy as np
from numba import njit,prange
from eri_kernel_r19 import records
from range_kernel_r25 import primitive_lr

@njit(cache=False)
def contract(k,l,off,p,cent,degree,c,w,omega,deriv):
    E=0.;g=np.zeros((3,3))
    for u in range(off[k],off[k+1]):
        for v in range(off[l],off[l+1]):
            ee,gg=primitive_lr(p[u],cent[u],degree[k],c[u],p[v],cent[v],degree[l],c[v],deriv,omega)
            z=w[u]*w[v];E+=z*ee;g+=z*gg
    return E,g

@njit(cache=False,parallel=True)
def matrix(off,p,cent,degree,c,w,omega):
    N=len(degree);M=np.zeros((N,N))
    for k in prange(N):
        for l in range(k+1):
            e,_=contract(k,l,off,p,cent,degree,c,w,omega,False);M[k,l]=M[l,k]=e
    return M

@njit(cache=False,parallel=True)
def derivative(ij,atoms,weights,natoms,off,p,cent,degree,c,w,omega):
    N=len(ij);buf=np.zeros((N,natoms,3))
    for k in prange(N):
        for l in range(k+1):
            weight=weights[k,l]+(weights[l,k] if k!=l else 0.)
            if weight==0.:continue
            a,b=atoms[ij[k,0]],atoms[ij[k,1]];cc,d=atoms[ij[l,0]],atoms[ij[l,1]]
            if a==b and b==cc and cc==d:continue
            _,g=contract(k,l,off,p,cent,degree,c,w,omega,True)
            for t in range(3):
                buf[k,a,t]+=weight*g[0,t];buf[k,b,t]+=weight*g[1,t];buf[k,cc,t]+=weight*g[2,t];buf[k,d,t]-=weight*(g[0,t]+g[1,t]+g[2,t])
    return buf.sum(axis=0)

@njit(cache=False)
def exchange_weights(P,pair,N):
    W=np.zeros((N,N));n=P.shape[1]
    for s in range(2):
        for a in range(n):
            for b in range(n):
                for c in range(n):
                    for d in range(n):W[pair[a,b],pair[c,d]]-=.5*P[s,a,c]*P[s,b,d]
    return W

class LongRangeExchange:
    def __init__(self,x,b,res,omega):
        n=len(b[0]);self.n=n;self.omega=omega;self.natoms=len(x);self.atoms=b[0]
        if n>16 or np.max(b[1].sum(1))>2:raise ValueError('R25 LC reference limited to <=16 Cartesian AOs, s/p/d')
        if not np.isfinite(omega) or omega<=0:raise ValueError('Positive finite omega required')
        i,j=np.tril_indices(n);self.ij=np.column_stack([i,j]);N=len(i);self.pair=np.empty((n,n),dtype=np.int64);self.pair[i,j]=self.pair[j,i]=np.arange(N)
        res.check(8*(n**4+N*N+N*len(x)*3),'R25 bounded LR reference')
        self.rec=records(x,b,self.ij,res);M=matrix(*self.rec,omega)
        if not np.isfinite(M).all():raise RuntimeError('Nonfinite LR ERIs')
        self.tensor=M[self.pair[:,:,None,None],self.pair[None,None,:,:]]
    def k(self,P):return np.einsum('sbd,abcd->sac',P,self.tensor,optimize=True)
    def grad(self,P):
        w=exchange_weights(P,self.pair,len(self.ij));return derivative(self.ij,self.atoms,w,self.natoms,*self.rec,self.omega)
