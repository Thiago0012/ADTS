import bootstrap_r12
import numpy as np,time,json
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from basis_r7 import basis
from gradient_r18 import two_body as legacy_gradient
from packed_eri_r12 import prepare,col
from eri_kernel_r19 import records,column,two_body
set_num_threads(4)
def log(**d):print(json.dumps(d),flush=True)
with threadpool_limits(limits=1):
 rng=np.random.default_rng(19)
 els=('Si','O');x=np.array([[.1,.2,-.1],[2.8,.7,-.3]]);b=basis(els,'6-31+g(d,p)-6d');i,j=np.tril_indices(len(b[0]));ij=np.column_stack([i,j]);rec=records(x,b,ij);off=rec[0];m=off[-1];nt=int(np.max(np.prod(b[1][i]+b[1][j]+1,axis=1)))
 ps=np.empty(m);P=np.empty((m,3));ix=np.zeros((m,nt,3),np.int64);ws=np.zeros((m,nt));nn=np.empty(m,np.int64);args=(off,ps,P,ix,ws,nn);prepare(x,np.array([14.,8.]),*b,ij,*args)
 for p in (-1,0,37,len(i)-1):
  a=col(p,*args);c=column(p,*rec);err=np.max(abs(a-c));log(test='ERI column',pivot=p,error=float(err));assert err<1e-10
 piv=np.array([0,37,80,200,len(i)-1]);U=rng.normal(size=(len(piv),len(i)))*.02
 a=legacy_gradient(x,*b,ij,piv,U);c=two_body(len(x),b[0],ij,piv,U,*rec).sum(0);err=np.max(abs(a-c));log(test='ERI gradient',error=float(err));assert err<1e-10
 for n in (1,4):
  set_num_threads(n);ts=[]
  for fun in (lambda:legacy_gradient(x,*b,ij,piv,U),lambda:two_body(len(x),b[0],ij,piv,U,*rec).sum(0)):
   times=[]
   for k in range(3):t=time.perf_counter();fun();times.append(time.perf_counter()-t)
   ts.append(float(np.median(times)))
  log(test='gradient timing',threads=n,legacy=ts[0],new=ts[1],speedup=ts[0]/ts[1])
