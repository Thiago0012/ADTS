'''Small independent benchmark oracle: all-electron nonrelativistic FCI/STO-3G, H only.
Not a production electronic structure package. Coordinates bohr, E hartree.
'''
import numpy as np
from scipy.special import erf
from itertools import combinations,product
from functools import lru_cache
A=np.array([3.425250914, .6239137298, .1688554040]); C=np.array([.1543289673,.5353281423,.4446345422]); W=C*(2*A/np.pi)**.75

def boys(t):
 t=np.asarray(t); z=np.sqrt(np.maximum(t,1e-30));return np.where(t<1e-8,1-t/3+t*t/10,np.sqrt(np.pi)*erf(z)/(2*z))

def integrals(x):
 x=np.asarray(x,float);n=len(x);a=np.tile(A,n);w=np.tile(W,n);r=np.repeat(x,3,axis=0);p=a[:,None]+a[None,:];ab=a[:,None]*a[None,:]/p;d2=np.sum((r[:,None]-r[None,:])**2,axis=-1);P=(a[:,None,None]*r[:,None,:]+a[None,:,None]*r[None,:,:])/p[:,:,None];pref=w[:,None]*w[None,:]*np.exp(-ab*d2);S=pref*(np.pi/p)**1.5;T=S*ab*(3-2*ab*d2);V=-2*np.pi/p*pref*np.sum(boys(p[:,:,None]*np.sum((P[:,:,None,:]-x[None,None,:,:])**2,axis=-1)),axis=-1)
 # (ab|cd) primitive quartet
 pp=p[:,:,None,None];qq=p[None,None,:,:];dd=np.sum((P[:,:,None,None,:]-P[None,None,:,:,:])**2,axis=-1);eri=2*np.pi**2.5*pref[:,:,None,None]*pref[None,None,:,:]/(pp*qq*np.sqrt(pp+qq))*boys(pp*qq/(pp+qq)*dd)
 return S.reshape(n,3,n,3).sum((1,3)),(T+V).reshape(n,3,n,3).sum((1,3)),eri.reshape(n,3,n,3,n,3,n,3).sum((1,3,5,7))

def act(b,i,create):
 if bool(b&(1<<i))==create:return None
 return b^(1<<i), (-1)**((b&((1<<i)-1)).bit_count())

@lru_cache(None)
def operators(n,na,nb):
 det=[sum(1<<i for i in a)+sum(1<<(i+n) for i in b) for a in combinations(range(n),na) for b in combinations(range(n),nb)];ix={b:i for i,b in enumerate(det)};D=len(det);one=np.zeros((D,D,n,n));two=np.zeros((D,D,n,n,n,n));s2=np.eye(D)*((na-nb)/2)**2
 for j,b in enumerate(det):
  for p,q,s in product(range(n),range(n),range(2)):
   t=act(b,q+s*n,False)
   if t:
    u=act(t[0],p+s*n,True)
    if u:one[ix[u[0]],j,p,q]+=t[1]*u[1]
  for p,q,r,s,sp,st in product(range(n),range(n),range(n),range(n),range(2),range(2)):
   # (pq|rs) a+_p a+_r a_s a_q
   t=act(b,q+sp*n,False)
   if not t:continue
   u=act(t[0],s+st*n,False)
   if not u:continue
   v=act(u[0],r+st*n,True)
   if not v:continue
   z=act(v[0],p+sp*n,True)
   if z:two[ix[z[0]],j,p,q,r,s]+=.5*t[1]*u[1]*v[1]*z[1]
  # S^2 = M_s^2 + (S+S- + S-S+)/2
  for a,c in [(0,1),(1,0)]:
   for p,q in product(range(n),repeat=2):
    t=act(b,q+a*n,False)
    if not t:continue
    u=act(t[0],q+c*n,True)
    if not u:continue
    v=act(u[0],p+c*n,False)
    if not v:continue
    z=act(v[0],p+a*n,True)
    if z:s2[ix[z[0]],j]+=.5*t[1]*u[1]*v[1]*z[1]
 return one,two,s2

def energy(x,na,nb,details=False):
 x=np.asarray(x,float).reshape(-1,3);n=len(x);r=np.linalg.norm(x[:,None]-x[None,:],axis=-1);pairs=r[np.triu_indices(n,1)]
 if np.any(pairs<.45):raise ValueError('collision')
 S,h,eri=integrals(x);v,U=np.linalg.eigh(S)
 if v.min()<1e-8:raise ValueError('ill-conditioned overlap')
 X=(U/np.sqrt(v))@U.T;h=X@h@X;eri=np.einsum('ia,jb,kc,ld,ijkl->abcd',X,X,X,X,eri,optimize=True);o,t,s2=operators(n,na,nb);H=np.einsum('ijab,ab->ij',o,h)+np.einsum('ijabcd,abcd->ij',t,eri);assert np.max(abs(H-H.T))<1e-9
 e,V=np.linalg.eigh(H);E=float(e[0]+np.sum(1/pairs));spin=float(V[:,0]@s2@V[:,0]);return (E,spin,float(e[1]-e[0]) if len(e)>1 else None) if details else E
