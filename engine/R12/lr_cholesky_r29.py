"""Experimental fixed-anchor LR Cholesky (R29); not production integrated. Pivoted LR Cholesky with exact fixed-pivot reverse derivative (experimental).
Reuse full-kernel Hermite records; no LR screening or geometry-dependent damping.
Bounded in-memory implementation. Independent direct LR reference remains R25.
"""
import numpy as np,time
from numba import njit,prange
from lr_exchange_r25 import contract
from adjoint_r12 import reverse_blocks,emit
from adjoint_r20 import canonicalize

@njit(cache=False,parallel=True)
def column_lr(k,off,p,cent,degree,c,w,omega):
    N=len(degree);v=np.empty(N)
    for j in prange(N):
        jj=np.int64(j);ll=jj if k<0 else np.int64(k);e,_=contract(jj,ll,off,p,cent,degree,c,w,omega,False);v[j]=e
    return v

@njit(cache=False,parallel=True)
def weighted_lr(ij,atoms,pivots,U,natoms,off,p,cent,degree,c,w,omega):
    # Parallelize each row's packed pair range; deterministic reduction over rows.
    N=len(ij);rank=len(pivots);nt=min(16,N);G=np.zeros((rank*nt,natoms,3))
    for task in prange(rank*nt):
        row=task//nt;part=task%nt;l=pivots[row];cc,d=atoms[ij[l,0]],atoms[ij[l,1]]
        for k in range(part*N//nt,(part+1)*N//nt):
            wt=U[row,k]
            if wt==0.:continue
            a,b=atoms[ij[k,0]],atoms[ij[k,1]]
            if a==b and b==cc and cc==d:continue
            _,g=contract(k,l,off,p,cent,degree,c,w,omega,True)
            for j in range(3):
                G[task,a,j]+=wt*g[0,j];G[task,b,j]+=wt*g[1,j];G[task,cc,j]+=wt*g[2,j];G[task,d,j]-=wt*(g[0,j]+g[1,j]+g[2,j])
    return G.sum(axis=0)

class LongRangeCholesky:
    def __init__(self,x,b,res,omega,full_factors,tol=1e-10,fixed_pivots=None):
        self.n=len(b[0]);self.omega=float(omega);self.res=res;self.atoms=b[0];self.natoms=len(x)
        if not np.isfinite(omega) or omega<=0 or self.n>40 or np.max(b[1].sum(1))>2:raise ValueError('R26 bounded LR Cholesky: <=40 s/p/d Cartesian AOs, positive omega')
        if not np.isfinite(tol) or not 1e-12<=tol<=1e-6:raise ValueError('LR Cholesky tolerance outside tested numerical range')
        self.ij=full_factors.ij;self.rec=full_factors.records;i,j=self.ij.T;N=len(i);self.pivots=[];self.tol=tol
        # conservative includes full-factor records and adjoints; no RSS guarantee.
        res.check(getattr(full_factors,'record_memory',0)+8*(3*N*N+16*N*self.natoms*3+40*self.n*self.n),'R26 LR work')
        start=time.perf_counter();diag=column_lr(-1,*self.rec,self.omega);L=np.empty((N,N))
        if not np.isfinite(diag).all() or diag.min() < -1e-12:raise RuntimeError('Invalid LR diagonal')
        if fixed_pivots is not None:
            fixed_pivots=list(fixed_pivots)
            if not fixed_pivots or len(set(fixed_pivots))!=len(fixed_pivots) or any(type(i)!=int or i<0 or i>=N for i in fixed_pivots):raise ValueError('Invalid LR fixed-pivot sequence')
        for k in range(N if fixed_pivots is None else len(fixed_pivots)):
            p=int(np.argmax(diag)) if fixed_pivots is None else fixed_pivots[k];pivot=diag[p]
            if fixed_pivots is None and pivot<=tol:break
            if not np.isfinite(pivot) or pivot<=0:raise RuntimeError('LR anchor nonpositive pivot')
            v=column_lr(p,*self.rec,self.omega)
            if k:v-=L[:k,p]@L[:k]
            if abs(v[p]-pivot)>max(1e-9,1e-6*pivot):raise RuntimeError('LR pivot mismatch')
            L[k]=v/np.sqrt(pivot);diag-=L[k]**2;diag[p]=0.;self.pivots.append(p)
            if np.min(diag)<-1e-8:raise RuntimeError('LR non-PSD residual')
        self.L=L[:len(self.pivots)].copy();self.max_residual=float(np.max(diag));self.seconds=time.perf_counter()-start
        if self.max_residual>tol:raise RuntimeError('LR residual exceeds tolerance')
        self.meta=dict(rank=len(self.pivots),pairs=N,max_residual=self.max_residual,tolerance=tol,seconds=self.seconds,pivots=list(self.pivots),pivot_policy='adaptive; fixed-pivot derivatives' if fixed_pivots is None else 'fixed',kernel='LR Hermite Cholesky')
        emit(res,'LR_CHOLESKY_COMPLETE',**self.meta)
    def k(self,P):
        i,j=self.ij.T;K=np.zeros_like(P);same=np.array_equal(P[0],P[1]);nspin=1 if same else 2
        for l in self.L:
            B=np.empty((self.n,self.n));B[i,j]=B[j,i]=l
            for s in range(nspin):K[s]+=B@P[s]@B
        if same:K[1]=K[0]
        return K
    def grad(self,P):
        i,j=self.ij.T;w=1+(i!=j);U=np.empty_like(self.L)
        for k,l in enumerate(self.L):
            B=np.empty((self.n,self.n));B[i,j]=B[j,i]=l
            G=-sum(p@B@p for p in P);U[k]=w*G[i,j]
        reverse_blocks([self.L],self.pivots,U,16,self.res);canonicalize(U,self.pivots)
        if not np.isfinite(U).all():raise RuntimeError('Nonfinite LR adjoint')
        return weighted_lr(self.ij,self.atoms,np.asarray(self.pivots,dtype=np.int64),U,self.natoms,*self.rec,self.omega)
