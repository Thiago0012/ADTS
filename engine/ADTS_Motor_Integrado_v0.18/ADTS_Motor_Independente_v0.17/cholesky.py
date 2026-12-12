from gaussian import *
@njit(cache=False)
def prepare_pairs(x,Z,A,L,expn,W,ns):
 n=len(A);pairs=n*(n+1)//2;maxp=expn.shape[1]**2
 ps=np.zeros((pairs,maxp)); P=np.zeros((pairs,maxp,3));ix=np.zeros((pairs,maxp,12,3),np.int64);ws=np.zeros((pairs,maxp,12));nn=np.zeros((pairs,maxp),np.int64);counts=np.zeros(pairs,np.int64);ij=np.zeros((pairs,2),np.int64)
 S=np.zeros((n,n));h=np.zeros((n,n));k=0
 for i in range(n):
  for j in range(i+1):
   ij[k,0]=i;ij[k,1]=j;v=0.;s=0.;m=0
   for a in range(ns[i]):
    for b in range(ns[j]):
     aa=expn[i,a];bb=expn[j,b];wi=W[i,a]*W[j,b];p=aa+bb;center=(aa*x[A[i]]+bb*x[A[j]])/p;I,w=coeffs(aa,bb,L[i],L[j],x[A[i]],x[A[j]]);w*=wi
     ps[k,m]=p;P[k,m]=center;nn[k,m]=len(w);ix[k,m,:len(w)]=I;ws[k,m,:len(w)]=w
     s+=wi*overlap(aa,bb,L[i],L[j],x[A[i]],x[A[j]]);v+=wi*kinetic(aa,bb,L[i],L[j],x[A[i]],x[A[j]])
     for c in range(len(x)):v+=Z[c]*nuclear(p,center,I,w,x[c])
     m+=1
   S[i,j]=S[j,i]=s;h[i,j]=h[j,i]=v;counts[k]=m;k+=1
 return S,h,ij,counts,ps,P,ix,ws,nn
@njit(cache=False)
def pair_eri(k,l,counts,ps,P,ix,ws,nn):
 v=0.
 for m in range(counts[k]):
  for o in range(counts[l]):
   nk=nn[k,m];nl=nn[l,o];v+=coulomb(ps[k,m],P[k,m],ix[k,m,:nk],ws[k,m,:nk],ps[l,o],P[l,o],ix[l,o,:nl],ws[l,o,:nl])
 return v
@njit(cache=False,parallel=True)
def diagonals(counts,ps,P,ix,ws,nn):
 v=np.zeros(len(counts))
 for k in prange(len(v)):v[k]=pair_eri(k,k,counts,ps,P,ix,ws,nn)
 return v
@njit(cache=False,parallel=True)
def column(p,counts,ps,P,ix,ws,nn):
 v=np.zeros(len(counts))
 for k in prange(len(v)):v[k]=pair_eri(k,p,counts,ps,P,ix,ws,nn)
 return v

def decompose(x,z,b,tol=1e-8,maxrank=1500):
 n=len(b[0]);N=n*(n+1)//2;cap=min(N,maxrank);maxp=b[2].shape[1]**2
 # Conservative preallocation bound for the pair coefficient buffers + factor storage.
 if N*maxp*(12*3*8+12*8+5*8)+N*cap*8+cap*n*n*8>1_500_000_000:raise MemoryError('Pair/Cholesky working-set budget exceeded')
 S,h,ij,*args=prepare_pairs(x,z,*b);diag=diagonals(*args)
 if np.min(diag)<-1e-10:raise RuntimeError('Negative Coulomb diagonal')
 if N*cap*8>1_000_000_000:raise MemoryError('Cholesky budget')
 L=np.zeros((cap,N));d=diag.copy();rank=0
 for k in range(cap):
  p=int(np.argmax(d));pivot=d[p]
  if pivot<=tol:break
  col=column(p,*args)
  if k:col-=L[:k,p]@L[:k]
  if abs(col[p]-pivot)>max(1e-8,1e-6*pivot):raise RuntimeError('Inconsistent Cholesky pivot')
  L[k]=col/np.sqrt(pivot);d-=L[k]**2;d[p]=0.;rank=k+1
  if np.min(d)<-1e-7:raise RuntimeError('Non-PSD residual')
 if np.max(d)>tol:raise RuntimeError('Cholesky rank budget exhausted')
 B=np.zeros((rank,n,n));i,j=ij.T;B[:,i,j]=L[:rank];B[:,j,i]=L[:rank]
 return S,h,B,dict(rank=rank,npair=N,max_residual=float(np.max(d)),tolerance=tol)
