"""Restricted closed-shell singlet orbital stability (common spatial rotations only).
Finite difference XC response, analytic Coulomb/exchange. Not triplet/spin-breaking stability."""
import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import LinearOperator,eigsh

def response(out,d,step=1e-5):
 if out['method'] not in ('pbe','pbe0','lc-lda-pbec') or out['na']!=out['nb'] or out['dielectric'] is not None:raise ValueError('Gas closed-shell KS only')
 if np.linalg.norm(d['P'][0]-d['P'][1])>1e-7:raise ValueError('Not restricted')
 C=d['C'][0];ep=d['eps'][0];n=out['na'];nv=C.shape[1]-n;P=d['P'].sum(axis=0);O=C[:,:n];V=C[:,n:];g=d['g'];gx=d['gex'] if d['gex'] is not None else g;ax=out['exact_exchange'] if out['method']=='pbe0' else 1. if out['method']=='lc-lda-pbec' else 0.;xc=d['xc']
 def jk(t,q,ex=False):
  if out['eri']=='dense':return np.einsum('prqs,rs->pq' if ex else 'pqrs,rs->pq',t,q,optimize=True)
  return np.einsum('lpr,lqr->pq',t@q,t,optimize=True) if ex else np.einsum('lpq,l->pq',t,np.einsum('lrs,rs->l',t,q,optimize=True),optimize=True)
 def mv(w):
  w=np.asarray(w).reshape(nv,n);t=V@w@O.T;dP=2*(t+t.T);norm=np.linalg.norm(w);h=step/max(norm,1e-30)
  # Actual orbital rotations preserve PSD density, avoid negative-density perturbations.
  k=np.zeros((n+nv,n+nv));k[n:,:n]=w;k[:n,n:]=-w.T
  cp=C@expm(h*k);cm=C@expm(-h*k);vp=xc.compute(2*cp[:,:n]@cp[:,:n].T)[1];vm=xc.compute(2*cm[:,:n]@cm[:,:n].T)[1];dv=(vp-vm)/(2*h)
  f=jk(g,dP)-ax*.5*jk(gx,dP,True)+dv
  return (4*((ep[n:,None]-ep[None,:n])*w+V.T@f@O)).ravel()
 return n*nv,mv

def lowest(out,d,step=1e-5):
 m,mv=response(out,d,step)
 if not m:return dict(status='no_rotation_space')
 if m<=60:
  H=np.column_stack([mv(v) for v in np.eye(m)]);asym=np.max(abs(H-H.T));w,U=np.linalg.eigh((H+H.T)/2);v=U[:,0];e=w[0]
 else:
  w,U=eigsh(LinearOperator((m,m),matvec=mv,dtype=float),k=1,which='SA',tol=1e-6,maxiter=250,v0=np.random.default_rng(17).normal(size=m));e=w[0];v=U[:,0];asym=None
 res=np.linalg.norm(mv(v)-e*v)
 return dict(dimension=m,curvature=float(e),residual=float(res),asymmetry=None if asym is None else float(asym),status='unstable_restricted' if e<-1e-5 else 'positive_restricted_only' if e>1e-5 else 'inconclusive',mode=v.tolist())

def spin_response(out,d,step=1e-5):
 """Real independent alpha/beta rotations with spin-dependent XC response."""
 if not out.get('unrestricted') or out['dielectric'] is not None:raise ValueError('Requires unrestricted gas KS')
 C=d['C'];ep=d['eps'];occ=(out['na'],out['nb']);n=out['norb'];sizes=[(n-k)*k for k in occ];g=d['g'];gx=d['gex'] if d['gex'] is not None else g;ax=out['exact_exchange'] if out['method']=='pbe0' else 1. if out['method']=='lc-lda-pbec' else 0.;xc=d['xc']
 def jk(t,q,ex=False):
  if out['eri']=='dense':return np.einsum('prqs,rs->pq' if ex else 'pqrs,rs->pq',t,q,optimize=True)
  return np.einsum('lpr,lqr->pq',t@q,t,optimize=True) if ex else np.einsum('lpq,l->pq',t,np.einsum('lrs,rs->l',t,q,optimize=True),optimize=True)
 def mv(w):
  v=np.asarray(w);blocks=[v[:sizes[0]].reshape(n-occ[0],occ[0]),v[sizes[0]:].reshape(n-occ[1],occ[1])];dp=[];pp=[];pm=[];h=step/max(np.linalg.norm(v),1e-30)
  for c,k,b in zip(C,occ,blocks):
   t=c[:,k:]@b@c[:,:k].T;dp.append(t+t.T);K=np.zeros((n,n));K[k:,:k]=b;K[:k,k:]=-b.T;cp=c@expm(h*K);cm=c@expm(-h*K);pp.append(cp[:,:k]@cp[:,:k].T);pm.append(cm[:,:k]@cm[:,:k].T)
  J=jk(g,dp[0]+dp[1]);dv=(xc.compute(np.array(pp))[1]-xc.compute(np.array(pm))[1])/(2*h)
  return np.concatenate([(2*((e[k:,None]-e[None,:k])*b+c[:,k:].T@(J-ax*jk(gx,p,True)+vv)@c[:,:k])).ravel() for c,k,b,e,p,vv in zip(C,occ,blocks,ep,dp,dv)])
 return sum(sizes),mv

def spin_lowest(out,d,step=1e-5):
 m,mv=spin_response(out,d,step)
 if m==0:return dict(status='no_rotation_space')
 if m<=60:
  H=np.column_stack([mv(v) for v in np.eye(m)]);asym=float(np.max(abs(H-H.T)));w,U=np.linalg.eigh((H+H.T)/2);v=U[:,0];e=w[0]
 else:
  w,U=eigsh(LinearOperator((m,m),matvec=mv,dtype=float),k=1,which='SA',tol=1e-6,maxiter=250,v0=np.random.default_rng(17).normal(size=m));e=w[0];v=U[:,0];asym=None
 residual=float(np.linalg.norm(mv(v)-e*v));status='inconclusive' if residual>1e-5 or (asym is not None and asym>1e-5) else 'unstable' if e<-1e-5 else 'positive_real_collinear_only' if e>1e-5 else 'near_degenerate'
 return dict(dimension=m,curvature=float(e),residual=residual,asymmetry=asym,status=status,mode=v.tolist())
