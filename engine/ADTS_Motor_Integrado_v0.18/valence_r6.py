"""CNDO-inspired Gaussian valence SCF; not canonical CNDO/2 or xTB. Screening only."""
import numpy as np
from scipy.linalg import eigh
from engine import basis,DIIS
from gaussian import njit,overlap,coulomb
EV=27.211386245988
PARAM={'H':(1,7.176,7.176,9.),'C':(4,14.051,5.572,21.),'N':(5,19.316,7.275,25.),'O':(6,25.390,9.111,31.),'F':(7,32.272,11.080,39.),'Na':(1,2.804,1.302,7.720),'Al':(3,7.771,2.995,11.301),'Si':(4,10.033,4.133,13.065),'Cl':(7,21.591,8.708,22.330)}
@njit(cache=False)
def val_integrals(x,A,L,ex,w,ns,sidx):
 n=len(A);m=len(x);S=np.eye(n);G=np.zeros((m,m));J=np.zeros((1,3),np.int64)
 for i in range(n):
  for j in range(i):
   v=0.
   for a in range(ns[i]):
    for b in range(ns[j]):v+=w[i,a]*w[j,b]*overlap(ex[i,a],ex[j,b],L[i],L[j],x[A[i]],x[A[j]])
   S[i,j]=S[j,i]=v
 for i in range(m):
  a=sidx[i]
  for j in range(i+1):
   b=sidx[j];v=0.
   for k in range(ns[a]):
    for l in range(ns[a]):
     p=ex[a,k]+ex[a,l];u=np.array([w[a,k]*w[a,l]])
     for r in range(ns[b]):
      for t in range(ns[b]):
       q=ex[b,r]+ex[b,t];z=np.array([w[b,r]*w[b,t]])
       v+=coulomb(p,x[i],J,u,q,x[j],J,z)
   G[i,j]=G[j,i]=v
 return S,G

def matrices(elements,x):
 els=tuple(elements);x=np.asarray(x,float).reshape(-1,3)
 if len(x)!=len(els) or not np.isfinite(x).all() or any(e not in PARAM for e in els):raise ValueError('Unsupported valence model or geometry')
 A,L,ex,w,ns=basis(els,'sto-3g');ids=[];sidx=[]
 for i,e in enumerate(els):
  a=np.where(A==i)[0];k=a[-1:] if e=='H' else a[-4:];sidx.append(len(ids));ids.extend(k)
 A,L,ex,w,ns=[a[ids] for a in (A,L,ex,w,ns)]
 if len(A)>600:raise MemoryError('Valence pilot orbital budget exceeded')
 S,G=val_integrals(x,A,L,ex,w,ns,np.array(sidx));z,Is,Ip,beta=np.array([PARAM[e] for e in els]).T
 i,j=np.triu_indices(len(x),1);r=np.linalg.norm(x[i]-x[j],axis=1)
 if np.any(r<.35):raise ValueError('Nuclear collision')
 B=-.5*(beta[A,None]+beta[None,A])/EV*S;B[A[:,None]==A[None,:]]=0.
 diag=-np.where(L.sum(axis=1)==0,Is[A],Ip[A])/EV+.5*np.diag(G)[A]-(G@z)[A]
 np.fill_diagonal(B,diag)
 return B,G[A[:,None],A[None,:]],A,z,float(np.sum(z[i]*z[j]/r)),S

def scf_valence(elements,x,charge=0,mult=1,maxiter=220,details=False):
 if not isinstance(charge,int) or not isinstance(mult,int) or mult<1:raise ValueError('Invalid integer charge/spin')
 h,g,A,z,En,S=matrices(elements,x);n=len(h);ne=int(z.sum())-charge;na=(ne+mult-1)//2;nb=ne-na
 if ne<=0 or na-nb!=mult-1 or nb<0 or na>n:raise ValueError('Invalid valence electron count/spin')
 def diag(f,k):
  e,c=eigh(f);return c[:,:k]@c[:,:k].T
 P=np.array([diag(h,k) for k in (na,nb)]);diis=DIIS();last=np.inf
 for it in range(1,maxiter+1):
  D=P.sum(axis=0);J=g@np.diag(D);F=h+np.diag(J)-g*P;E=float(np.sum(D*h)+.5*np.diag(D)@J-.5*np.sum(g*P*P)+En);err=F@P-P@F;r=np.linalg.norm(err)
  if abs(E-last)<1e-10 and r<1e-8:break
  fd=diis.add(F,err) if it>3 else F;pn=np.array([diag(f,k) for f,k in zip(fd,(na,nb))]);P=.25*P+.75*pn if it<=5 else pn;last=E
 else:raise RuntimeError('Valence SCF not converged')
 pn=np.array([diag(f,k) for f,k in zip(F,(na,nb))]);
 if np.linalg.norm(pn-P)>1e-5:raise RuntimeError('Valence Aufbau mismatch')
 pop=np.bincount(A,weights=np.diag(P.sum(axis=0)),minlength=len(z));out=dict(E=E,iterations=it,residual=float(r),valence_electrons=ne,norb=n,charges=(z-pop).tolist(),method='ADTS-CNDO-G (experimental)',reference_eligible=False)

 return (out,P) if details else out
