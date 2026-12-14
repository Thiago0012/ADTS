import bootstrap_r12
import numpy as np, time,tempfile,json
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from basis_r7 import basis
from resources_r7 import Resources
from input_r20 import read_xyz
from eri_kernel_r19 import records,two_body
from eri_control_r20 import evaluate,pair_bounds
from gradient_r20 import gradient
from adjoint_r20 import checked_inner,condition,canonicalize
from adjoint_r12 import reverse_blocks

def log(**x):print(json.dumps(x),flush=True)
def timed(fn,n=2):
 t=[];g=None
 for _ in range(n):
  s=time.perf_counter();g=fn();t.append(time.perf_counter()-s)
 return min(t),g
set_num_threads(4)
with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
 r=Resources(1200,td,128);els,x=read_xyz(__import__('sys').argv[1]);b=basis(tuple(els),'6-31+g(d,p)-6d');i,j=np.tril_indices(len(b[0]));ij=np.column_stack((i,j));rec=records(x,b,ij,r);rng=np.random.default_rng(2020);piv=np.array([len(ij)//2]);U=rng.normal(size=(1,len(ij)))*1e-7
 # warm both implementations; exclude JIT from timings
 two_body(len(x),b[0],ij,piv,U,*rec);evaluate(len(x),b[0],ij,piv,U,rec)
 for n in (1,2,4):
  set_num_threads(n);t0,g0=timed(lambda:two_body(len(x),b[0],ij,piv,U,*rec).sum(0));t1,(g,s)=timed(lambda:evaluate(len(x),b[0],ij,piv,U,rec));err=float(np.max(abs(g-g0)));log(test='real_geometry_single_pivot',threads=n,old_s=t0,new_s=t1,speedup=t0/t1,error=err,**s);assert err<1e-12
 # real molecular inner projection branch: H2 in well-conditioned basis
 a,g=gradient(['H','H'],np.array([[0.,0.,0.],[0.,0.,1.4]]),method='hf',res=r,adjoint_mode='inner',chol_tol=1e-9);log(test='inner_actual_H2',energy=a['E'],control=a['eri_gradient_control']);assert a['eri_gradient_control']['adjoint']['used']=='inner'
 # higher rank synthetic test with deliberately well-conditioned SPD construction
 n=700;rr=400;A=rng.normal(size=(n,n));M=A@A.T/n+np.eye(n);p=list(range(rr));R=np.linalg.cholesky(M[np.ix_(p,p)]);L=np.linalg.solve(R,M[p]);H=rng.normal(size=(n,6));H=H@H.T*.01;G=2*L@H;blocks=[L[k:k+32] for k in range(0,rr,32)];t0=time.perf_counter();U0=reverse_blocks(blocks,p,G.copy(),32);t0=time.perf_counter()-t0;U1=G.copy();t1=time.perf_counter();resid=checked_inner(blocks,p,U1);t1=time.perf_counter()-t1;canonicalize(U0,p);canonicalize(U1,p);err=float(np.max(abs(U1-U0)));V=rng.normal(size=(n,n));V=(V+V.T)*.5;V/=np.linalg.norm(V);h=1e-4
 def energy(MM):
  LL=np.linalg.solve(np.linalg.cholesky(MM[np.ix_(p,p)]),MM[p]);return np.sum((LL@H)*LL)
 fd=(energy(M+h*V)-energy(M-h*V))/(2*h);fd_err=abs(fd-np.sum(U1*V[p]));log(test='inner_synthetic_rank400',rank=rr,rcond=condition(blocks,p),old_s=t0,new_s=t1,solve_residual=resid,canonical_error=err,fd_error=fd_err);assert err<1e-9 and fd_err<1e-7
