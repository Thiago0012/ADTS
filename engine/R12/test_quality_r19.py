import bootstrap_r12
import numpy as np,tempfile,json,sys
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from resources_r7 import Resources
from gradient_r19 import gradient
from engine_r19 import scf
from eri_kernel_r19 import column
from input_r18 import read_xyz
from derivative_audit_r19 import directional_check
set_num_threads(4)
def log(**kw): print(json.dumps(kw),flush=True)
with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
 r=Resources(1000,td,128);els=['O','H'];x=np.array([[0.,0.,0.],[.2,.1,1.83]]);kw=dict(charge=-1,method='hf',name='6-31+g(d,p)-6d',res=r,chol_tol=1e-9)
 a,d=scf(els,x,details=True,**kw)
 try:
  f=d['g'];L=np.vstack(f.blocks);M=np.column_stack([column(k,*f.records) for k in range(len(f.ij))]);R=M-L.T@L;err=float(np.max(abs(R)));J,K=f.jk(d['P']);ii,jj=f.ij.T;D=d['P'].sum(0);jp=M@(D[ii,jj]*(1+(ii!=jj)));J0=np.empty_like(D);J0[ii,jj]=J0[jj,ii]=jp
  # Dense direct four-index contraction on this small test only.
  lookup=np.empty(D.shape,int);lookup[ii,jj]=lookup[jj,ii]=np.arange(len(ii));eri=M[lookup[:,:,None,None],lookup[None,None,:,:]];K0=np.array([np.einsum('ilkj,lk->ij',eri,p) for p in d['P']]);log(test='dense_cholesky',pairs=len(ii),rank=len(L),max_residual=err,tolerance=kw['chol_tol'],J_error=float(np.max(abs(J-J0))),K_error=float(np.max(abs(K-K0))),matrix_symmetry=float(np.max(abs(M-M.T))));assert err<1.01*kw['chol_tol'] and np.max(abs(K-K0))<1e-6
 finally:d['g'].close()
 ref,gref=gradient(els,x,**dict(kw,chol_tol=1e-11));
 for tol in (1e-6,1e-8,1e-9,1e-10):
  b,g=gradient(els,x,**dict(kw,chol_tol=tol));log(test='threshold_sweep',tol=tol,rank=b['eri_meta']['rank'],energy_error=abs(b['E']-ref['E']),gradient_error=float(np.max(abs(g-gref))))
 v=np.random.default_rng(19).normal(size=x.shape);v-=v.mean(0)
 def eg(xx):
  a,g=gradient(els,xx,**kw);return a['E'],g
 rows=directional_check(eg,x,v);log(test='directional_curvature',rows=rows);assert max(row['gradient_directional_error_Eh_per_bohr'] for row in rows)<1e-6
