"""Independent H-only FCI benchmark with s/p Gaussian basis. Atomic units."""
import numpy as np
from math import pi,exp,sqrt,erf
from itertools import combinations
from functools import lru_cache
from numba import njit
from scipy.sparse.linalg import eigsh, LinearOperator
from scipy.linalg import eigh
S0=([3.425250914,.6239137298,.1688554040],[.1543289673,.5353281423,.4446345422],0)
DZ=[([13.01,1.962,.4446,.122],[.019685,.137977,.478148,.501240],0),([.122],[1.],0)]
TZ=[([33.865,5.09479,1.15879],[.0254938,.190373,.852161],0),([.325840],[1.],0),([.102741],[1.],0)]
BASES={'sto-3g':[S0],'cc-pvdz-s':DZ,'cc-pvdz':DZ+[([.727],[1.],1)],'6-311g':TZ,'6-311g**':TZ+[([.75],[1.],1)],'aug-cc-pvdz':DZ+[([.02974],[1.],0),([.727],[1.],1),([.141],[1.],1)]}
TV=[([33.87,5.095,1.159,.3258,.1027],[.006068,.045308,.202822,.503903,.383421],0),([.3258],[1.],0),([.1027],[1.],0),([1.407],[1.],1),([.388],[1.],1)]
BASES.update({"cc-pvtz-sp":TV,"cc-pvtz":TV+[([1.057],[1.],2)]})
@njit(cache=False)
def herm(a,b,i,j,A,B):
 p=a+b; P=(a*A+b*B)/p
 c=np.zeros(i+j+3);c[0]=exp(-a*b/p*(A-B)**2)
 for k in range(i+j):
  d=np.zeros_like(c); delta=P-(A if k<i else B)
  for t in range(k+2):d[t]=delta*c[t]+(c[t-1]/(2*p) if t>0 else 0)+(t+1)*c[t+1]
  c=d
 return c
@njit(cache=False)
def overlap(a,b,L,M,A,B):
 v=(pi/(a+b))**1.5
 for k in range(3):v*=herm(a,b,L[k],M[k],A[k],B[k])[0]
 return v
@njit(cache=False)
def kinetic(a,b,L,M,A,B):
 v=b*(2*np.sum(M)+3)*overlap(a,b,L,M,A,B)
 for k in range(3):
  m=M.copy();m[k]+=2;v-=2*b*b*overlap(a,b,L,m,A,B)
  if M[k]>=2:
   m=M.copy();m[k]-=2;v-=.5*M[k]*(M[k]-1)*overlap(a,b,L,m,A,B)
 return v
@njit(cache=False)
def boysvec(T,n):
 f=np.zeros(n+1)
 if T>20:
  f[0]=.5*sqrt(pi/T)*erf(sqrt(T))
  for m in range(n):f[m+1]=((2*m+1)*f[m]-exp(-T))/(2*T)
 else:
  for m in range(n+1):
   s=1.; term=1.
   for k in range(1,150):
    term*=T/(m+k+.5);s+=term
    if term<1e-16*s:break
   f[m]=exp(-T)*s/(2*m+1)
 return f
@njit(cache=False)
def R(t,u,v,n,D,f):
 if t==0 and u==0 and v==0:return f[n]
 if t>0:return D[0]*R(t-1,u,v,n+1,D,f)+((t-1)*R(t-2,u,v,n+1,D,f) if t>1 else 0.)
 if u>0:return D[1]*R(t,u-1,v,n+1,D,f)+((u-1)*R(t,u-2,v,n+1,D,f) if u>1 else 0.)
 return D[2]*R(t,u,v-1,n+1,D,f)+((v-1)*R(t,u,v-2,n+1,D,f) if v>1 else 0.)
@njit(cache=False)
def coeffs(a,b,L,M,A,B):
 e0=herm(a,b,L[0],M[0],A[0],B[0]);e1=herm(a,b,L[1],M[1],A[1],B[1]);e2=herm(a,b,L[2],M[2],A[2],B[2]);n=(L[0]+M[0]+1)*(L[1]+M[1]+1)*(L[2]+M[2]+1)
 idx=np.zeros((n,3),np.int64);w=np.zeros(n);k=0
 for t in range(L[0]+M[0]+1):
  for u in range(L[1]+M[1]+1):
   for v in range(L[2]+M[2]+1):
    idx[k,0]=t;idx[k,1]=u;idx[k,2]=v;w[k]=e0[t]*e1[u]*e2[v];k+=1
 return idx,w
@njit(cache=False)
def nuclear(p,P,I,w,C):
 D=P-C;f=boysvec(p*np.dot(D,D),4)
 for n in range(5):f[n]*=(-2*p)**n
 val=0.
 for i in range(len(w)):
  t,u,v=I[i];val+=w[i]*R(t,u,v,0,D,f)
 return -2*pi/p*val
@njit(cache=False)
def coulomb(p,P,I,w,q,Q,J,z):
 a=p*q/(p+q);D=P-Q;f=boysvec(a*np.dot(D,D),8)
 for n in range(9):f[n]*=(-2*a)**n
 val=0.
 for i in range(len(w)):
  if w[i]==0:continue
  for j in range(len(z)):
   if z[j]==0:continue
   t,u,v=I[i]+J[j];val+=w[i]*z[j]*(-1.)**(J[j,0]+J[j,1]+J[j,2])*R(t,u,v,0,D,f)
 return 2*pi**2.5/(p*q*sqrt(p+q))*val
@njit(cache=False)
def integrals_raw(x,A,L,expn,W,ns):
 n=len(A);pairs=n*(n+1)//2;maxp=expn.shape[1]**2
 ps=np.zeros((pairs,maxp)); P=np.zeros((pairs,maxp,3));ix=np.zeros((pairs,maxp,12,3),np.int64);ws=np.zeros((pairs,maxp,12));nn=np.zeros((pairs,maxp),np.int64);counts=np.zeros(pairs,np.int64);ij=np.zeros((pairs,2),np.int64)
 S=np.zeros((n,n));h=np.zeros((n,n));eri=np.zeros((n,n,n,n));k=0
 for i in range(n):
  for j in range(i+1):
   ij[k,0]=i;ij[k,1]=j;v=0.;s=0.;m=0
   for a in range(ns[i]):
    for b in range(ns[j]):
     aa=expn[i,a];bb=expn[j,b];wi=W[i,a]*W[j,b];p=aa+bb;center=(aa*x[A[i]]+bb*x[A[j]])/p;I,w=coeffs(aa,bb,L[i],L[j],x[A[i]],x[A[j]]);w*=wi
     ps[k,m]=p;P[k,m]=center;nn[k,m]=len(w);ix[k,m,:len(w)]=I;ws[k,m,:len(w)]=w
     s+=wi*overlap(aa,bb,L[i],L[j],x[A[i]],x[A[j]]);v+=wi*kinetic(aa,bb,L[i],L[j],x[A[i]],x[A[j]])
     for C in x:v+=nuclear(p,center,I,w,C)
     m+=1
   S[i,j]=S[j,i]=s;h[i,j]=h[j,i]=v;counts[k]=m;k+=1
 for k in range(pairs):
  i,j=ij[k]
  for l in range(k+1):
   a,b=ij[l];v=0.
   for m in range(counts[k]):
    for o in range(counts[l]):
     nk=nn[k,m];nl=nn[l,o];v+=coulomb(ps[k,m],P[k,m],ix[k,m,:nk],ws[k,m,:nk],ps[l,o],P[l,o],ix[l,o,:nl],ws[l,o,:nl])
   eri[i,j,a,b]=eri[j,i,a,b]=eri[i,j,b,a]=eri[j,i,b,a]=eri[a,b,i,j]=eri[b,a,i,j]=eri[a,b,j,i]=eri[b,a,j,i]=v
 return S,h,eri
@lru_cache(None)
def basis(n,name):
 A=[];L=[];e=[];w=[];ns=[]
 for a in range(n):
  for ex,co,l in BASES[name]:
   for ang in ([np.zeros(3,dtype=int)] if l==0 else np.eye(3,dtype=int) if l==1 else np.array([[2,0,0],[0,2,0],[0,0,2],[1,1,0],[1,0,1],[0,1,1]])):
    ex=np.array(ex);co=np.array(co);fac=3 if max(ang)==2 else 1;norm=(2*ex/pi)**.75*(4*ex)**(l/2)/sqrt(fac);ww=co*norm
    s=sum(ww[i]*ww[j]*(pi/(ex[i]+ex[j]))**1.5*fac/(2*(ex[i]+ex[j]))**l for i in range(len(ex)) for j in range(len(ex)))
    A.append(a);L.append(ang);ns.append(len(ex));e.append(np.pad(ex,(0,5-len(ex))));w.append(np.pad(ww/sqrt(s),(0,5-len(ex))))
 return np.array(A),np.array(L),np.array(e),np.array(w),np.array(ns)
def integrals(x,name):
 S,h,g=integrals_raw(np.asarray(x,float),*basis(len(x),name))
 if name=="cc-pvtz":
  # remove radial trace: transform normalized Cartesian d to 5 real solid harmonics
  C=np.zeros((15,14));C[:9,:9]=np.eye(9);C[9:12,9]=[-.5,-.5,1.];C[9:12,10]=[sqrt(3)/2,-sqrt(3)/2,0];C[12:15,11:14]=np.eye(3)
  U=np.kron(np.eye(len(x)),C);S=U.T@S@U;h=U.T@h@U;g=np.einsum('ia,jb,kc,ld,ijkl->abcd',U,U,U,U,g,optimize=True)
 return S,h,g
def solve(h,g,na,nb):
 n=len(h);G=g.transpose(0,2,1,3).reshape(n*n,n*n).copy()
 if (na,nb)==(1,0):
  e,U=eigh(h);return e[0],.75,0.
 if (na,nb)==(1,1):
  D=n*n
  def mv(v):
   C=v.reshape(n,n);return (h@C+C@h+(G@v).reshape(n,n)).ravel()
 elif (na,nb)==(2,1):
  i,j=np.triu_indices(n,1);m=len(i);D=m*n;a,b=i[:,None],j[:,None];c,d=i[None,:],j[None,:]
  Ha=h[a,c]*(b==d)-h[a,d]*(b==c)-h[b,c]*(a==d)+h[b,d]*(a==c)+g[a,c,b,d]-g[a,d,b,c]
  def mv(v):
   C=v.reshape(m,n);T=np.zeros((n,n,n));T[i,j,:]=C;T[j,i,:]=-C
   V=(G@T.transpose(0,2,1).reshape(n*n,n)).reshape(n,n,n).transpose(0,2,1)
   return (Ha@C+C@h+V[i,j,:]-V[j,i,:]).ravel()
 else:raise ValueError('Supported electron sectors (1,0),(1,1),(2,1) only')
 if D<=16:
  e,U=eigh(np.column_stack([mv(v) for v in np.eye(D)]));v=U[:,0];val=e[0]
 else:
  e,U=eigsh(LinearOperator((D,D),matvec=mv,dtype=float),k=1,which='SA',tol=2e-11,maxiter=3000,v0=np.random.default_rng(17).normal(size=D));val=e[0];v=U[:,0]
 residual=np.linalg.norm(mv(v)-val*v)
 if residual>1e-8:raise RuntimeError(f'CI residual {residual}')
 if na==1:
  C=v.reshape(n,n);s2=np.sum((C-C.T)**2)/2
 else:
  T=np.zeros((n,n,n));T[i,j,:]=v.reshape(m,n);T[j,i,:]=-v.reshape(m,n);a,b,c=np.array(list(combinations(range(n),3))).T if n>=3 else np.empty((3,0),int)
  s2=.75+np.sum((T[a,b,c]-T[a,c,b]+T[b,c,a])**2)
 return float(val),float(s2),float(residual)
def energy(x,na,nb,name='cc-pvdz',details=False):
 x=np.asarray(x,float).reshape(-1,3);dist=np.linalg.norm(x[:,None]-x[None,:],axis=-1)[np.triu_indices(len(x),1)]
 if np.any(dist<.45) or not np.all(np.isfinite(x)):raise ValueError('Invalid geometry')
 S,h,g=integrals(x,name);s,U=eigh(S)
 if min(s)<1e-8:raise ValueError('Near-linear dependency')
 X=(U/np.sqrt(s))@U.T;h=X@h@X;g=np.einsum('ia,jb,kc,ld,ijkl->abcd',X,X,X,X,g,optimize=True)
 e,spin,res=solve(h,g,na,nb);e+=np.sum(1/dist)
 return dict(E=float(e),S2=spin,residual=res,overlap_min=float(min(s)),norb=len(s)) if details else float(e)
