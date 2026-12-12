"""Matrix-free real UHF stability diagnostic and occupied-space continuity.
A positive lowest real collinear curvature is local evidence, not global/spin-pure certification.
"""
import numpy as np
from scipy.sparse.linalg import LinearOperator,eigsh
from scipy.linalg import eigh
from engine import basis
from engine_r4 import scf
from gaussian import njit,overlap

def response_operator(out,d):
 if out['method']!='hf' or out['dielectric'] is not None:raise ValueError('Only gas HF stability implemented')
 C=d['C'];ep=d['eps'];P=d['P'];g=d['g'];occ=(out['na'],out['nb']);n=out['norb'];shapes=[(n-k,k) for k in occ];sizes=[a*b for a,b in shapes];m=sum(sizes)
 def mv(v):
  v=np.asarray(v).ravel();blocks=[v[:sizes[0]].reshape(shapes[0]),v[sizes[0]:].reshape(shapes[1])];dp=[]
  for c,k,w in zip(C,occ,blocks):
   a=c[:,k:]@w@c[:,:k].T;dp.append(a+a.T)
  dp=np.array(dp);D=dp.sum(axis=0)
  if out['eri']=='dense':J=np.einsum('pqrs,rs->pq',g,D,optimize=True);K=np.einsum('prqs,ars->apq',g,dp,optimize=True)
  else:J=np.einsum('lpq,l->pq',g,np.einsum('lrs,rs->l',g,D,optimize=True),optimize=True);K=np.array([np.einsum('lpr,lqr->pq',g@p,g,optimize=True) for p in dp])
  return np.concatenate([(2*(c[:,k:].T@(J-kk)@c[:,:k]+(e[k:,None]-e[None,:k])*w)).ravel() for c,k,kk,e,w in zip(C,occ,K,ep,blocks)])
 return m,mv

def lowest(out,d,tol=1e-8,maxiter=400):
 m,mv=response_operator(out,d);calls=0
 def f(v):
  nonlocal calls
  calls+=1;return mv(v)
 if not m:return dict(status='no_rotation_space',dimension=0)
 if m<=4:H=np.column_stack([f(v) for v in np.eye(m)]);w,V=eigh((H+H.T)/2);val=w[0];vec=V[:,0]
 else:
  op=LinearOperator((m,m),matvec=f,dtype=float);w,V=eigsh(op,k=1,which='SA',tol=tol,maxiter=maxiter,v0=np.random.default_rng(17).normal(size=m));val=w[0];vec=V[:,0]
 residual=np.linalg.norm(f(vec)-val*vec)
 if residual>1e-6:raise RuntimeError('Orbital Ritz residual too large')
 return dict(dimension=m,min_curvature=float(val),ritz_residual=float(residual),hvp_calls=calls,status='unstable' if val<-1e-6 else 'locally_positive' if val>1e-6 else 'near_degenerate',spin_contamination=out['S2']-((out['na']-out['nb'])/2)*((out['na']-out['nb'])/2+1))
@njit(cache=False)
def cross_overlap(x,y,A,L,ex,w,ns):
 n=len(A);S=np.zeros((n,n))
 for i in range(n):
  for j in range(n):
   for a in range(ns[i]):
    for b in range(ns[j]):S[i,j]+=w[i,a]*w[j,b]*overlap(ex[i,a],ex[j,b],L[i],L[j],x[A[i]],y[A[j]])
 return S

def continuity(els,x,y,out1,d1,out2,d2):
 for k in ('basis','na','nb','method'):
  if out1[k]!=out2[k]:raise ValueError('Incompatible states')
 s=cross_overlap(np.asarray(x,float),np.asarray(y,float),*basis(tuple(els),out1['basis']));res=[]
 for k,c1,c2 in zip((out1['na'],out1['nb']),d1['C'],d2['C']):
  a=np.linalg.svd(c1[:,:k].T@s@c2[:,:k],compute_uv=False);res.append(a.tolist())
 return dict(occupied_singular_values=res,minimum_overlap=min((v for a in res for v in a),default=1.),warning='Requires same atom mapping and Cartesian frame; diagnostic, not state identity proof')
