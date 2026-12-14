import bootstrap_r12
import numpy as np,json,time
from threadpoolctl import threadpool_limits
from adjoint_r12 import reverse_blocks
from adjoint_r19 import inner_projection

def factor(M,r):
    d=np.diag(M).copy();L=[];p=[]
    for k in range(r):
        j=int(np.argmax(d));v=M[:,j].copy()
        if L:
            a=np.array(L);v-=a[:,j]@a
        l=v/np.sqrt(d[j]);L.append(l);p.append(j);d-=l*l;d[j]=0
    return np.array(L),p

def fixed(M,p):
    C=M[p,:];R=np.linalg.cholesky(M[np.ix_(p,p)]);return np.linalg.solve(R,C)
with threadpool_limits(limits=1):
 rng=np.random.default_rng(19)
 for n,r in ((40,12),(40,40),(900,100)):
    A=rng.normal(size=(n,n));M=A@A.T/n+.1*np.eye(n);L,p=factor(M,r);blocks=[L[k:k+16] for k in range(0,r,16)]
    X=rng.normal(size=(n,5));H=X@X.T*.01;G=2*L@H
    t=time.perf_counter();U0=reverse_blocks(blocks,p,G.copy(),16);old=time.perf_counter()-t
    t=time.perf_counter();U1=inner_projection(blocks,p,G.copy(),128);new=time.perf_counter()-t
    D=rng.normal(size=(n,n));D=(D+D.T)*.5;D/=np.linalg.norm(D);g0=np.sum(U0*D[p]);g1=np.sum(U1*D[p]);step=1e-4
    def E(m):
        a=fixed(m,p);return np.sum((a@H)*a)
    fd=(E(M+step*D)-E(M-step*D))/(2*step);err=abs(g0-g1)
    print(json.dumps(dict(n=n,rank=r,old=old,new=new,speedup=old/new,error=err,fd_error=abs(fd-g1))),flush=True)
    assert err<1e-9 and abs(fd-g1)<1e-6
