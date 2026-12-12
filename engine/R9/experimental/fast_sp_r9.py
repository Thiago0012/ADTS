"""Specialized s/p pair contraction and first derivatives, same unscreened integrals.
Hermite recurrence from R5; R polynomial closed form to order five.
"""
import numpy as np
from math import sqrt,pi
from numba import njit,prange
from gaussian_r5 import coeffs,boysvec
from fast_eri import fv,rr
@njit(cache=False,parallel=True)
def col_sp(p,off,ps,P,ix,ws,nn):
 out=np.empty(len(off)-1)
 for k in prange(len(out)):
  k=np.int64(k);l=np.int64(p) if p>=0 else k;val=0.
  for m in range(off[k],off[k+1]):
   a0=ps[m]
   for o in range(off[l],off[l+1]):
    b0=ps[o];a=a0*b0/(a0+b0);x,y,z=P[m]-P[o];f=fv(a*(x*x+y*y+z*z),a);v=0.
    for i in range(nn[m]):
     if ws[m,i]==0:continue
     t,u,w=ix[m,i]
     for j in range(nn[o]):
      if ws[o,j]==0:continue
      T,U,W=ix[o,j];v+=ws[m,i]*ws[o,j]*(-1 if (T+U+W)%2 else 1)*rr(t+T,u+U,w+W,x,y,z,f)
    val+=v*2*pi**2.5/(a0*b0*sqrt(a0+b0))
  out[k]=val
 return out
@njit(cache=False)
def arrays(x,A,L,ex,co,ns,ij):
 off=np.zeros(len(ij)+1,np.int64)
 for k in range(len(ij)):
  i,j=ij[k];off[k+1]=off[k]+ns[i]*ns[j]
 m=off[-1];ps=np.empty(m);P=np.empty((m,3));I=np.zeros((m,20,3),np.int64);C=np.zeros((m,20,7));nn=np.zeros(m,np.int64)
 # full set of Hermite orders with total <=3; include zero coefficients.
 inds=np.full((4,4,4),-1,np.int64);ls=np.empty((20,3),np.int64);k=0
 for t in range(4):
  for u in range(4-t):
   for v in range(4-t-u):inds[t,u,v]=k;ls[k]=np.array([t,u,v]);k+=1
 for k in range(len(ij)):
  i,j=ij[k];m=off[k];ra=x[A[i]];rb=x[A[j]]
  for a in range(ns[i]):
   for b in range(ns[j]):
    aa=ex[i,a];bb=ex[j,b];p=aa+bb;ps[m]=p;P[m]=(aa*ra+bb*rb)/p;w=co[i,a]*co[j,b];l=L[i].copy();r=L[j].copy();idx,c=coeffs(aa,bb,l,r,ra,rb)
    for h in range(len(c)):
     t,u,v=idx[h];C[m,inds[t,u,v],0]+=w*c[h]
    for s in range(2):
     for d in range(3):
      orig=l[d] if s==0 else r[d]
      if s==0:l[d]+=1
      else:r[d]+=1
      idx,c=coeffs(aa,bb,l,r,ra,rb)
      for h in range(len(c)):
       t,u,v=idx[h];C[m,inds[t,u,v],1+s*3+d]+=w*2*(aa if s==0 else bb)*c[h]
      if s==0:l[d]-=1
      else:r[d]-=1
      if orig:
       if s==0:l[d]-=1
       else:r[d]-=1
       idx,c=coeffs(aa,bb,l,r,ra,rb)
       for h in range(len(c)):
        t,u,v=idx[h];C[m,inds[t,u,v],1+s*3+d]-=w*orig*c[h]
       if s==0:l[d]+=1
       else:r[d]+=1
    # compact nonzero rows
    k2=0
    for h in range(20):
     if np.any(C[m,h]!=0.):I[m,k2]=ls[h];C[m,k2]=C[m,h];k2+=1
    nn[m]=k2;m+=1
 return off,ps,P,I,C,nn
@njit(inline='always')
def pw(x,n):
 r=1.
 for k in range(n):r*=x
 return r
@njit(inline='always')
def rval(t,u,v,x,y,z,f):
 n=t+u+v;val=pw(x,t)*pw(y,u)*pw(z,v)*f[n]
 if t>=2:val+=t*(t-1)*.5*pw(x,t-2)*pw(y,u)*pw(z,v)*f[n-1]
 if u>=2:val+=u*(u-1)*.5*pw(x,t)*pw(y,u-2)*pw(z,v)*f[n-1]
 if v>=2:val+=v*(v-1)*.5*pw(x,t)*pw(y,u)*pw(z,v-2)*f[n-1]
 if t>=4:val+=t*(t-1)*(t-2)*(t-3)/8.*pw(x,t-4)*pw(y,u)*pw(z,v)*f[n-2]
 if u>=4:val+=u*(u-1)*(u-2)*(u-3)/8.*pw(x,t)*pw(y,u-4)*pw(z,v)*f[n-2]
 if v>=4:val+=v*(v-1)*(v-2)*(v-3)/8.*pw(x,t)*pw(y,u)*pw(z,v-4)*f[n-2]
 if t>=2 and u>=2:val+=t*(t-1)*u*(u-1)*.25*pw(x,t-2)*pw(y,u-2)*pw(z,v)*f[n-2]
 if t>=2 and v>=2:val+=t*(t-1)*v*(v-1)*.25*pw(x,t-2)*pw(y,u)*pw(z,v-2)*f[n-2]
 if u>=2 and v>=2:val+=u*(u-1)*v*(v-1)*.25*pw(x,t)*pw(y,u-2)*pw(z,v-2)*f[n-2]
 return val
@njit(cache=False,parallel=True)
def grad_cols(x,A,ij,pivots,U,off,ps,P,I,C,nn):
 G=np.zeros((len(pivots),len(x),3))
 for pp in prange(len(pivots)):
  k,l=ij[pivots[pp]];a2=A[k];a3=A[l]
  for uu in range(len(ij)):
   i,j=ij[uu];a0=A[i];a1=A[j];wt=U[pp,uu]
   if wt==0 or (a0==a1 and a0==a2 and a0==a3):continue
   g=np.zeros(9)
   for m in range(off[uu],off[uu+1]):
    p=ps[m]
    for o in range(off[pivots[pp]],off[pivots[pp]+1]):
     q=ps[o];a=p*q/(p+q);xx,yy,zz=P[m]-P[o];T=a*(xx*xx+yy*yy+zz*zz);f=boysvec(T,5)
     for k0 in range(6):f[k0]*=(-2*a)**k0
     scale=wt*2*pi**2.5/(p*q*sqrt(p+q))
     for h in range(nn[m]):
      c=C[m,h,0];t,u,v=I[m,h]
      for h2 in range(nn[o]):
       d=C[o,h2,0];T,U0,V=I[o,h2]
       if c==0 and d==0:continue
       if t+u+v+T+U0+V>5:continue
       R=scale*(-1 if (T+U0+V)%2 else 1)*rval(t+T,u+U0,v+V,xx,yy,zz,f)
       if d!=0:
        for z in range(6):g[z]+=R*d*C[m,h,z+1]
       if c!=0:
        for z in range(3):g[6+z]+=R*c*C[o,h2,z+1]
   for z in range(3):
    G[pp,a0,z]+=g[z];G[pp,a1,z]+=g[3+z];G[pp,a2,z]+=g[6+z];G[pp,a3,z]-=g[z]+g[3+z]+g[6+z]
 return G.sum(0)
@njit(cache=False,parallel=True)
def grad_surface(x,A,ij,D,p,s,owner,q,off,ps,P,I,C,nn):
 G=np.zeros((len(p),len(x),3))
 for k in prange(len(p)):
  beta=1/(2*s[k]**2);o=owner[k]
  for uu in range(len(ij)):
   i,j=ij[uu];a0=A[i];a1=A[j];wt=q[k]*D[i,j]*(1 if i==j else 2)
   if wt==0 or (a0==o and a1==o):continue
   for m in range(off[uu],off[uu+1]):
    pp=ps[m];a=pp*beta/(pp+beta);xx,yy,zz=P[m]-p[k];f=fv(a*(xx*xx+yy*yy+zz*zz),a);scale=-wt*2*pi**2.5/(pp*beta*sqrt(pp+beta))*(beta/pi)**1.5
    for h in range(nn[m]):
     t,u,v=I[m,h];r=scale*rr(t,u,v,xx,yy,zz,f)
     for z in range(3):
      v0=r*C[m,h,z+1];v1=r*C[m,h,z+4];G[k,a0,z]+=v0;G[k,a1,z]+=v1;G[k,o,z]-=v0+v1
 return G.sum(0)
