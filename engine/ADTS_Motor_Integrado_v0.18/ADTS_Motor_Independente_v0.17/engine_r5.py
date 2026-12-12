"""Independent all-electron SCF, atomic units. No external quantum program."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('NUMBA_NUM_THREADS','4')
import numpy as np
from scipy.linalg import eigh
from functools import lru_cache
from math import pi,sqrt
from basis_data import BASES,Z
from gaussian import integrals_raw
@lru_cache(None)
def basis(elements,name):
 A=[];L=[];e=[];w=[];ns=[]
 for a,el in enumerate(elements):
  if el not in BASES[name]:raise ValueError(f'Unsupported element {el} in {name}')
  for ex,co,l in BASES[name][el]:
   for ang in ([np.zeros(3,dtype=int)] if l==0 else np.eye(3,dtype=int) if l==1 else np.array([[2,0,0],[0,2,0],[0,0,2],[1,1,0],[1,0,1],[0,1,1]])):
    ex=np.asarray(ex);co=np.asarray(co);fac=3 if max(ang)==2 else 1;ww=co*(2*ex/pi)**.75*(4*ex)**(l/2)/sqrt(fac)
    s=sum(ww[i]*ww[j]*(pi/(ex[i]+ex[j]))**1.5*fac/(2*(ex[i]+ex[j]))**l for i in range(len(ex)) for j in range(len(ex)))
    A.append(a);L.append(ang);ns.append(len(ex));e.append(np.pad(ex,(0,6-len(ex))));w.append(np.pad(ww/sqrt(s),(0,6-len(ex))))
 return np.array(A),np.array(L),np.array(e),np.array(w),np.array(ns)
def integrals(elements,x,name='sto-3g',screen=1e-10,ghost=None):
 elements=tuple(elements);x=np.asarray(x,float).reshape(-1,3)
 if len(elements)!=len(x) or not np.isfinite(x).all():raise ValueError('Invalid geometry')
 z=np.array([Z[e] for e in elements],float);z[np.asarray(ghost,dtype=bool) if ghost is not None else np.zeros(len(z),bool)]=0.;i,j=np.triu_indices(len(x),1);d=np.linalg.norm(x[i]-x[j],axis=1)
 if np.any(d<.35):raise ValueError('Nuclear collision')
 b=basis(elements,name);n=len(b[0]);memory=n**4*8
 if memory>1_000_000_000:raise MemoryError('Dense ERI budget exceeded')
 S,h,g=integrals_raw(x,z,*b,screen)
 return S,h,g,float(np.sum(z[i]*z[j]/d))
def occupations(elements,charge,mult,n):
 if not isinstance(charge,int) or not isinstance(mult,int) or mult<1:raise ValueError('Integer charge/multiplicity required')
 ne=sum(Z[e] for e in elements)-charge;na=(ne+mult-1)//2;nb=ne-na
 if ne<=0 or na-nb!=mult-1 or nb<0 or na>n:raise ValueError('Incompatible electron count or multiplicity')
 return na,nb
class DIIS:
 def __init__(self):self.fs=[];self.es=[]
 def add(self,f,e):
  self.fs.append(f.copy());self.es.append(e.ravel().copy());self.fs=self.fs[-8:];self.es=self.es[-8:]
  if len(self.fs)<2:return f
  E=np.array(self.es);B=E@E.T;B/=max(np.max(abs(B)),1e-30);n=len(B);A=np.zeros((n+1,n+1));A[:n,:n]=B+1e-12*np.eye(n);A[-1,:n]=A[:n,-1]=-1;rhs=np.zeros(n+1);rhs[-1]=-1
  try:c=np.linalg.solve(A,rhs)[:-1]
  except np.linalg.LinAlgError:return f
  if np.max(abs(c))>100:return f
  return np.einsum('i,ijkm->jkm',c,np.array(self.fs))
def scf(elements,x,charge=0,mult=1,name='sto-3g',method='hf',maxiter=160,grid=(45,14,28),details=False,screen=1e-10,eri='dense',chol_tol=1e-8,dielectric=None,surface_n=74,solvent_model="smooth",initial_density=None,omega=.3,ax=.25,unrestricted=False,ghost=None):
 elements=tuple(elements);x=np.asarray(x,float).reshape(-1,3);b=basis(elements,name);ghost=np.zeros(len(elements),bool) if ghost is None else np.asarray(ghost,bool)
 if ghost.shape!=(len(elements),) or np.all(ghost):raise ValueError('Invalid ghost center mask')
 if dielectric is not None and np.any(ghost):raise ValueError('Ghost continuum unsupported')
 na,nb=occupations(tuple(e for i,e in enumerate(elements) if not ghost[i]),charge,mult,len(b[0]))
 if method not in ('hf','mp2','lda','pbe','pbe0','lc-lda-pbec'):raise ValueError('Unknown method')
 if method!='hf' and mult!=1 and not (unrestricted and method in ('pbe','pbe0','lc-lda-pbec')):raise ValueError('Open shells require unrestricted PBE/PBE0/LC or HF')
 if unrestricted and method not in ('pbe','pbe0','lc-lda-pbec'):raise ValueError('Unrestricted XC only PBE/PBE0/LC')
 if maxiter<1:raise ValueError('Positive SCF iteration limit required')
 if method in ('lda','pbe','pbe0','lc-lda-pbec') and (any(int(v)!=v or v<4 for v in grid) or len(elements)*np.prod(grid)*len(b[0])*8*(9 if method!='lda' else 4)>1_500_000_000):raise MemoryError('Invalid or excessive quadrature grid')
 meta={}
 if not 0<=ax<=1 or not np.isfinite(omega) or omega<=0:raise ValueError('Invalid hybrid parameters')
 if method=='lc-lda-pbec' and eri!='dense':raise ValueError('LR ERIs dense only')
 if dielectric is not None and method=='mp2':raise ValueError('Solvent MP2 not implemented')
 if eri=='dense':S,h,g,En=integrals(elements,x,name,screen,ghost)
 elif eri=='chol':
  from cholesky import decompose
  if len(x)!=len(elements) or not np.isfinite(x).all():raise ValueError('Invalid geometry')
  z=np.array([Z[e] for e in elements],float);z[np.asarray(ghost,dtype=bool) if ghost is not None else np.zeros(len(z),bool)]=0.;i,j=np.triu_indices(len(x),1);dd=np.linalg.norm(x[i]-x[j],axis=1)
  if np.any(dd<.35):raise ValueError('Nuclear collision')
  S,h,g,meta=decompose(x,z,b,chol_tol);En=float(np.sum(z[i]*z[j]/dd))
 else:raise ValueError('Unknown ERI backend')
 gex=None
 if method=='lc-lda-pbec':
  from gaussian_r5 import integrals_raw as range_int
  z=np.array([Z[e] for e in elements],float);z[ghost]=0.;_,_,gex=range_int(x,z,*b,screen,omega)
 s,U=eigh(S)
 if s[0]<1e-8:raise ValueError('Near-linear overlap dependency')
 X=(U/np.sqrt(s))@U.T
 def diag(F,n):
  eps,C=eigh(X.T@F@X);C=X@C;return eps,C,C[:,:n]@C[:,:n].T
 ea,ca,pa=diag(h,na);eb,cb,pb=diag(h,nb);P=np.array([pa,pb]) if initial_density is None else np.array(initial_density, float);diis=DIIS();last=np.inf
 if method in ('lda','pbe','pbe0','lc-lda-pbec'):
  if mult!=1 and not unrestricted:raise ValueError('Restricted DFT requires singlet')
  from lda import Grid
  if unrestricted:
   from spin_xc_r5 import SpinGrid
   xc=SpinGrid(elements,x,b,grid,method,omega,ax)
  elif method in ('pbe0','lc-lda-pbec'):
   from xc_r5 import XCGrid
   xc=XCGrid(elements,x,b,grid,method,omega,ax)
  else:xc=Grid(elements,x,b,grid,method)
 elif method not in ('hf','mp2'):raise ValueError('Unknown method')
 if initial_density is not None and method!='hf' and not unrestricted and np.linalg.norm(P[0]-P[1])>1e-10:raise ValueError('Restricted method requires equal spin densities')
 if method=='mp2' and mult!=1:raise ValueError('MP2 restricted only')
 field=None;solv_meta=None;solv_energy=0.
 if dielectric is not None:
  from solvent import ReactionField
  from smooth_solvent_r4 import SmoothField
  if solvent_model not in ("smooth","legacy"):raise ValueError("Unknown solvent model")
  field=(SmoothField if solvent_model=="smooth" else ReactionField)(elements,x,b,np.array([Z[e] for e in elements],float),dielectric,surface_n)
 def fock(P):
  nonlocal solv_meta,solv_energy
  D=P.sum(axis=0);J=np.einsum('pqrs,rs->pq',g,D,optimize=True) if eri=='dense' else np.einsum('lpq,l->pq',g,np.einsum('lrs,rs->l',g,D,optimize=True),optimize=True)
  if method in ('lda','pbe','pbe0','lc-lda-pbec'):
   exc,V,nint=xc.compute(P if unrestricted else D);F=h+J+V if unrestricted else np.array([h+J+V,h+J+V]);E=np.sum(D*h)+.5*np.sum(D*J)+exc+En
   if method in ('pbe0','lc-lda-pbec'):
    gx=g if gex is None else gex;factor=ax if method=='pbe0' else 1.
    K=np.einsum('prqs,ars->apq',gx,P,optimize=True) if eri=='dense' else np.array([np.einsum('lpr,lqr->pq',gx@p,gx,optimize=True) for p in P]);F-=factor*K;E-=.5*factor*np.sum(P*K)
  else:
   K=np.einsum('prqs,ars->apq',g,P,optimize=True) if eri=='dense' else np.array([np.einsum('lpr,lqr->pq',g@p,g,optimize=True) for p in P]);F=h+J-K;E=np.sum(D*h)+.5*np.sum(D*J)-.5*np.sum(P*K)+En;nint=None
  if field is not None:
   solv_energy,Vsol,solv_meta=field.compute(D);F=F+Vsol;E+=solv_energy
  return F,float(E),nint
 for it in range(1,maxiter+1):
  F,E,nint=fock(P);err=np.array([X.T@(f@p@S-S@p@f)@X for f,p in zip(F,P)]);r=np.linalg.norm(err)
  if abs(E-last)<1e-10 and r<1e-8:break
  Fd=diis.add(F,err) if it>2 else F
  ea,ca,pa=diag(Fd[0],na);eb,cb,pb=diag(Fd[1],nb);Pn=np.array([pa,pb]);P=.25*P+.75*Pn if it<=3 else Pn;last=E
 else:raise RuntimeError(f'SCF failed residual={r:.3e}, E={E:.12f}')
 ea,ca,pa=diag(F[0],na);eb,cb,pb=diag(F[1],nb)
 if np.linalg.norm(P-np.array([pa,pb]))>1e-5:raise RuntimeError('SCF solution fails Aufbau update')
 spin=(na-nb)/2;S2=spin*(spin+1)+nb-np.linalg.norm(ca[:,:na].T@S@cb[:,:nb])**2;ec=0.
 if method=='mp2':
  if na>=len(S):raise ValueError('No virtual orbitals')
  o=ca[:,:na];v=ca[:,na:];ovov=np.einsum('pqrs,pi,qa,rj,sb->iajb',g,o,v,o,v,optimize=True) if eri=='dense' else np.einsum('lia,ljb->iajb',np.einsum('lpq,pi,qa->lia',g,o,v,optimize=True),np.einsum('lpq,pi,qa->lia',g,o,v,optimize=True),optimize=True);de=ea[:na,None,None,None]+ea[None,None,:na,None]-ea[None,na:,None,None]-ea[None,None,None,na:]
  if np.max(de)>-1e-5:raise ValueError('MP2 small/invalid denominator')
  ec=float(np.sum(ovov*(2*ovov-ovov.transpose(0,3,2,1))/de))
 out=dict(E=E+ec,SCF_E=E,correlation=ec,norb=len(S),electrons=na+nb,na=na,nb=nb,iterations=it,residual=float(r),S2=float(S2),overlap_min=float(s[0]),density_trace=float(np.sum(P.sum(axis=0)*S)),grid_electrons=nint,method=method,basis=name,eri=eri,eri_meta=meta,dielectric=dielectric,solvation_electrostatic=solv_energy,solvent_meta=solv_meta)
 if method!='hf' and not unrestricted and np.linalg.norm(P[0]-P[1])>1e-7:raise RuntimeError('Restricted solution lost spin symmetry')
 out.update(ghost_centers=np.flatnonzero(ghost).tolist(),unrestricted=unrestricted,omega=omega if method=='lc-lda-pbec' else None,exact_exchange=ax if method=='pbe0' else None)
 return (out,dict(xc=xc if method in ('lda','pbe','pbe0','lc-lda-pbec') else None,gex=gex,field=field,P=P,F=F,C=(ca,cb),eps=(ea,eb),S=S,h=h,g=g,En=En)) if details else out