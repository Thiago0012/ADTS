"""R20: bounded derivative screening and deterministic work partitioning.
Bounds are mathematical real-arithmetic bounds, not interval-arithmetic certificates.
No screening of the ERI matrix or Cholesky residual is performed here.
"""
import numpy as np
from math import pi,sqrt
from numba import njit,prange,get_num_threads
from eri_kernel_r19 import primitive

@njit(cache=False)
def primitive_norm_bound(p,n,c,axis,channel):
    # Triangle bound on the Coulomb self integral of a primitive product
    # (or its derivative), evaluated at zero center separation. The nonzero
    # R(2i,2j,2k,0,0) is (2i-1)!!(2j-1)!!(2k-1)!! F-scaled[i+j+k].
    deg=n.copy()
    if axis>=0:deg[axis]+=1
    conv=np.zeros((3,11));df=np.ones(6)
    for t in range(1,6):df[t]=df[t-1]*(2*t-1)
    for ax in range(3):
        ch=channel if ax==axis else 0
        for i in range(deg[ax]+1):
            for j in range(deg[ax]+1):conv[ax,i+j]+=abs(c[ax,ch,i])*abs(c[ax,ch,j])
    val=0.
    for i in range(deg[0]+1):
        for j in range(deg[1]+1):
            for k in range(deg[2]+1):
                t=i+j+k;val+=conv[0,2*i]*conv[1,2*j]*conv[2,2*k]*df[i]*df[j]*df[k]*p**t/(2*t+1)
    # 2*rho = p, F_t(0)=1/(2t+1). Small inflation is not formal FP enclosure.
    return sqrt(val*2*pi**2.5/(p*p*sqrt(2*p)))*(1.+1e-12)

@njit(cache=False,parallel=True)
def pair_bounds(off,p,cent,degree,c,w):
    n=len(off)-1;B=np.zeros(n);D=np.zeros((n,2,3))
    for i in prange(n):
        for u in range(off[i],off[i+1]):
            aw=abs(w[u]);B[i]+=aw*primitive_norm_bound(p[u],degree[i],c[u],-1,0)
            for j in range(2):
                for ax in range(3):D[i,j,ax]+=aw*primitive_norm_bound(p[u],degree[i],c[u],ax,j+1)
    return B,D

def screen_rows(U,pivots,B,D,budget):
    """Budget per chunk. A bound for every component, including center D=-A-B-C.
    Sum of selected bounds <= budget. Never screen a nonfinite bound.
    """
    U=np.asarray(U);keep=U!=0;bounds=[];skipped=0
    if budget<=0:return keep,0.,0
    if not np.isfinite(B).all() or not np.isfinite(D).all():raise FloatingPointError('Nonfinite derivative screening bounds')
    dd=np.max(D.sum(axis=1),axis=1);da=np.max(D[:,0],axis=1)
    for i,l in enumerate(pivots):
        v=abs(U[i])*(dd*B[l]+B*da[l]);active=np.flatnonzero(keep[i]);order=active[np.argsort(v[active],kind='stable')];cs=np.cumsum(v[order]);n=int(np.searchsorted(cs,budget/len(pivots)*(1.-1e-10),side='right'))
        if n:
            keep[i,order[:n]]=False;bounds.append(float(cs[n-1]));skipped+=n
    return keep,float(sum(bounds)),skipped

def task_plan(off,degree,pivots,workers,active):
    """Split even a single expensive pivot across workers. Fixed task output order.
    Estimated cost uses primitive counts and angular recurrence size. LPT bins.
    """
    counts=np.diff(off);n=len(counts);nt=max(1,min(n,workers*4));tasks=[];costs=[]
    for pp,l in enumerate(pivots):
        weights=counts.astype(float)*counts[l]*np.prod(degree+degree[l]+2,axis=1)*active[pp]
        if not np.any(weights):continue
        cs=np.r_[0.,np.cumsum(weights)];cuts=np.unique(np.r_[0,np.searchsorted(cs,np.linspace(0,cs[-1],nt+1)[1:-1]),n]);
        for a,b in zip(cuts[:-1],cuts[1:]):
            if b>a:tasks.append((pp,int(a),int(b)));costs.append(float(cs[b]-cs[a]))
    loads=np.zeros(workers);bins=[[] for _ in range(workers)]
    for j in sorted(range(len(tasks)),key=lambda j:(-costs[j],j)):
        k=int(np.argmin(loads));bins[k].append(j);loads[k]+=costs[j]
    order=np.array([i for b in bins for i in b],np.int64);starts=np.r_[0,np.cumsum([len(b) for b in bins])].astype(np.int64)
    return np.asarray(tasks,np.int64).reshape(-1,3),order,starts,loads

@njit(cache=False,parallel=True)
def work_kernel(natom,A,ij,pivots,U,keep,tasks,order,starts,off,p,cent,degree,c,w):
    gs=np.zeros((len(tasks),natom,3))
    for lane in prange(len(starts)-1):
        for idx in range(starts[lane],starts[lane+1]):
            task=order[idx];pp,start,stop=tasks[task];l=pivots[pp];k0,k1=ij[l];a2=A[k0];a3=A[k1]
            for k in range(start,stop):
                i,j=ij[k];a0=A[i];a1=A[j];wt=U[pp,k]
                if not keep[pp,k] or wt==0 or (a0==a3 and a1==a3 and a2==a3):continue
                for u in range(off[k],off[k+1]):
                    for v in range(off[l],off[l+1]):
                        _,g=primitive(p[u],cent[u],degree[k],c[u],p[v],cent[v],degree[l],c[v],True)
                        scale=wt*w[u]*w[v]
                        for s in range(3):
                            a=a0 if s==0 else a1 if s==1 else a2
                            if a!=a3:
                                for ax in range(3):
                                    z=scale*g[s,ax];gs[task,a,ax]+=z;gs[task,a3,ax]-=z
    return gs

def evaluate(natom,A,ij,pivots,U,records,bounds=None,budget=0.,workers=None):
    # Fixed partition count independent of threads (up to 128 tiles per pivot)
    # preserves summation order across thread counts.
    workers=get_num_threads() if workers is None else int(workers)
    if workers<1:raise ValueError('Positive workers required')
    keep,bound,skipped=screen_rows(U,pivots,*bounds,budget) if bounds is not None else (np.asarray(U)!=0,0.,0)
    # Exact cancellation for quartets whose four functions share a center.
    aa=A[ij[:,0]];ab=A[ij[:,1]];structural=0
    for i,l in enumerate(pivots):
        if aa[l]==ab[l]:
            mask=(aa==aa[l])&(ab==aa[l]);structural+=int(np.count_nonzero(keep[i]&mask));keep[i,mask]=False
    tasks,order,starts,loads=task_plan(records[0],records[3],pivots,32,keep)
    # Scheduling lanes fixed at 32; Numba maps lanes to available threads.
    gs=work_kernel(natom,A,ij,pivots,U,keep,tasks,order,starts,*records)
    return gs.sum(0),dict(bound=bound,skipped=skipped,entries=int(U.size),structural_zeros=structural,zero_weights=int(np.count_nonzero(U==0)),tasks=len(tasks),lanes=len(loads),estimated_lane_ratio=float(loads.max()/max(loads.mean(),1e-300)))
