"""Sample on actual Rota C basis; no full SCF or full gradient performance claim."""
import bootstrap_r12
import numpy as np,time,json,sys
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from basis_r7 import basis,Z
from input_r18 import read_xyz
from packed_eri_r12 import prepare,col,Factors
from packed_eri_r19 import Factors as NewFactors
from gradient_r18 import two_body as oldgrad
from eri_kernel_r19 import records,column,two_body
set_num_threads(4)
def log(**kw): print(json.dumps(kw),flush=True)
with threadpool_limits(limits=1):
 els,x=read_xyz(sys.argv[1]);b=basis(tuple(els),'6-31+g(d,p)-6d');i,j=np.tril_indices(len(b[0]));ij=np.column_stack([i,j]);rec=records(x,b,ij);off=rec[0];m=off[-1];nt=int(np.max(np.prod(b[1][i]+b[1][j]+1,axis=1)));ps=np.empty(m);P=np.empty((m,3));ix=np.zeros((m,nt,3),np.int64);ws=np.zeros((m,nt));nn=np.empty(m,np.int64);args=(off,ps,P,ix,ws,nn);prepare(x,np.array([Z[e] for e in els],float),*b,ij,*args)
 rng=np.random.default_rng(19);piv=np.array([0,len(i)//4,len(i)//2,3*len(i)//4,len(i)-1]);U=rng.normal(size=(len(piv),len(i)))*1e-3
 t=time.monotonic();a=oldgrad(x,*b,ij,piv,U);c=two_body(len(x),b[0],ij,piv,U,*rec).sum(0);log(test='gradient_sample',basis=len(b[0]),pairs=len(i),pivots=piv.tolist(),error=float(np.max(abs(a-c))),translation=float(np.max(abs(c.sum(0)))),compile_included_s=time.monotonic()-t);assert np.max(abs(a-c))<1e-8
 aa=col(piv[2],*args);cc=column(piv[2],*rec);log(test='column_sample',error=float(np.max(abs(aa-cc))));assert np.max(abs(aa-cc))<1e-10
 for threads in (1,4):
  set_num_threads(threads)
  for label,old,new in [('gradient',lambda:oldgrad(x,*b,ij,piv,U),lambda:two_body(len(x),b[0],ij,piv,U,*rec).sum(0)),('column',lambda:col(piv[2],*args),lambda:column(piv[2],*rec))]:
   ts=[]
   for f in (old,new):
    times=[]
    for k in range(2):t=time.monotonic();f();times.append(time.monotonic()-t)
    ts.append(float(np.median(times)))
   log(test=label+'_timing',threads=threads,legacy_s=ts[0],new_s=ts[1],speedup=ts[0]/ts[1])
 # exact closed-shell exchange reuse, synthetic factors and density, not full rank.
 B=rng.normal(size=(64,len(i)))*.001;D=rng.normal(size=(len(b[0]),50));D=D@D.T*.001;P=np.array([D,D]);old=Factors([B],ij,len(b[0]),len(B));new=NewFactors([B],ij,len(b[0]),len(B));J,K=old.jk(P);j0,k0=new.jk(P);log(test='JK_closed_shell',J_error=float(np.max(abs(J-j0))),K_error=float(np.max(abs(K-k0))));assert np.array_equal(J,j0) and np.array_equal(K,k0)
 for label,P in [('closed',P),('open',np.array([D,.8*D]))]:
  J,K=old.jk(P);j0,k0=new.jk(P);assert np.array_equal(J,j0) and np.array_equal(K,k0)
  ts=[]
  for f in (old,new):
   times=[]
   for k in range(3):t=time.monotonic();f.jk(P);times.append(time.monotonic()-t)
   ts.append(float(np.median(times)))
  log(test='JK_'+label,legacy_s=ts[0],new_s=ts[1],speedup=ts[0]/ts[1])
