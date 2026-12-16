"""R31.2 candidate: unchanged screening and task scheduling, new Boys kernel."""
import numpy as np
from numba import njit,prange,get_num_threads
from eri_kernel_r312 import primitive_into
from eri_control_r20 import pair_bounds,screen_rows,task_plan

@njit(cache=False,parallel=True)
def work_kernel(natom,A,ij,pivots,U,keep,tasks,order,starts,off,p,cent,degree,c,w):
    gs=np.zeros((len(tasks),natom,3))
    for lane in prange(len(starts)-1):
        f=np.empty(10);delta=np.empty(3);conv=np.empty((3,4,10));g=np.empty((3,3))
        for idx in range(starts[lane],starts[lane+1]):
            task=order[idx];pp,start,stop=tasks[task];l=pivots[pp];k0,k1=ij[l];a2=A[k0];a3=A[k1]
            for k in range(start,stop):
                i,j=ij[k];a0=A[i];a1=A[j];wt=U[pp,k]
                if not keep[pp,k] or wt==0 or (a0==a3 and a1==a3 and a2==a3):continue
                for u in range(off[k],off[k+1]):
                    for v in range(off[l],off[l+1]):
                        primitive_into(p[u],cent[u],degree[k],c[u],p[v],cent[v],degree[l],c[v],True,f,delta,conv,g)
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
