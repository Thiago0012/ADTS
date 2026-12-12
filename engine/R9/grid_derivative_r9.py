"""Analytical nuclear derivative of atom-centered Becke quadrature, including moving grid.
No density response required for variational stationary KS energy; Pulay handled separately.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from xc_r5 import parts
from lda import pbe_partials

def ao_all(p,x,b):
 A,L,ex,co,ns=b;n=len(A);V=np.empty((len(p),n));G=np.empty((len(p),3,n));H=np.empty((len(p),3,3,n))
 for i in range(n):
  d=p-x[A[i]];rr=np.sum(d*d,axis=1);a=ex[i,:ns[i]];c=co[i,:ns[i]];e=np.exp(-rr[:,None]*a);r=e@c;r1=e@(c*a);r2=e@(c*a*a);l=L[i]
  def poly(shift):
   power=l-np.asarray(shift);return np.prod(d**np.maximum(power,0),axis=1)
  P=poly([0,0,0]);V[:,i]=r*P
  for k in range(3):
   u=np.eye(3,dtype=int)[k];Pk=l[k]*poly(u);G[:,k,i]=r*Pk-2*d[:,k]*r1*P
   for j in range(3):
    v=np.eye(3,dtype=int)[j];Pj=l[j]*poly(v);Pkj=l[k]*(l[j]-(k==j))*poly(u+v)
    H[:,k,j,i]=r*Pkj-2*r1*(d[:,k]*Pj+d[:,j]*Pk+(k==j)*P)+4*d[:,k]*d[:,j]*r2*P
 return V,G,H

def grid_gradient(x,b,D,order,method='pbe0',omega=.3,ax=.25,spin=False,block=128):
 x=np.asarray(x);N=len(x);nr,nt,nphi=order;u,w=leggauss(nr);t=(u+1)/2;rad=t/(1-t);rw=w/2*rad**2/(1-t)**2;c,cw=leggauss(nt);phi=np.arange(nphi)*2*np.pi/nphi;ang=np.stack(np.broadcast_arrays(np.sqrt(1-c[:,None]**2)*np.cos(phi),np.sqrt(1-c[:,None]**2)*np.sin(phi),c[:,None]+0*phi),axis=-1).reshape(-1,3);aw=np.repeat(cw,nphi)*2*np.pi/nphi;pts=(rad[:,None,None]*ang[None,:,:]).reshape(-1,3);weight=(rw[:,None]*aw).ravel();A=b[0];out=np.zeros_like(x);E=0.
 allpts=pts;allweight=weight
 for own in range(N):
  for start in range(0,len(allpts),block):
   pts=allpts[start:start+block];weight=allweight[start:start+block]
   p=pts+x[own];q=p[:,None]-x[None];d=np.linalg.norm(q,axis=-1);unit=q/np.maximum(d[:,:,None],1e-100);P=np.ones_like(d);dP=np.zeros((len(p),N,N,3))
   for i in range(N):
    for j in range(i):
     r=x[i]-x[j];R=np.linalg.norm(r);mu=np.clip((d[:,i]-d[:,j])/R,-1,1);der=np.zeros((len(p),N,3));der[:,own]+=(unit[:,i]-unit[:,j])/R;der[:,i]-=unit[:,i]/R+mu[:,None]*r/R**2;der[:,j]+=unit[:,j]/R+mu[:,None]*r/R**2
     for _ in range(3):der*=((1.5-1.5*mu**2)[:,None,None]);mu=1.5*mu-.5*mu**3
     for k,sign in [(i,-1),(j,1)]:
      f=(1+sign*mu)/2;dP[:,k]=dP[:,k]*f[:,None,None]+P[:,k,None,None]*(sign*.5*der);P[:,k]*=f
   denom=P.sum(axis=1);part=P[:,own]/denom;dp=(dP[:,own]-part[:,None,None]*dP.sum(axis=1))/denom[:,None,None];W=weight*part
   ao,g,h=ao_all(p,x,b)
   if spin:
    from spin_xc_r5 import spin_parts
    ads=[ao@P for P in D];r=[np.maximum(np.sum(ao*ad,axis=1),0.) for ad in ads];drs=[2*np.einsum('pki,pi->kp',g,ad) for ad in ads];e,v,dg_xc=spin_parts(r[0],r[1],drs[0],drs[1],method,omega,ax);dg_xc=dg_xc.transpose(0,2,1);densities=D
   else:
    AD=ao@D;rho0=np.sum(ao*AD,axis=1);rho=np.maximum(rho0,1e-20);dr=2*np.einsum('pki,pi->pk',g,AD);sig=np.sum(dr**2,axis=1);e,v,vs=pbe_partials(rho,sig) if method=='pbe' else parts(rho,sig,method,omega,ax);v=np.where(rho0>1e-20,v,0.)[None,:];dg_xc=(2*vs[:,None]*dr)[None,:,:];ads=[AD];densities=[D]
   E+=W@e;out+=np.einsum('p,p,pak->ak',weight,e,dp,optimize=True)
   for a in range(N):
    fac=(float(a==own)-(A==a).astype(float));dg=g*fac[None,None,:]
    for k,(Pmat,AD) in enumerate(zip(densities,ads)):
     d_rho=2*np.einsum('pki,pi->pk',dg,AD);d_dr=2*(np.einsum('pkli,pi->pkl',h*fac[None,None,None,:],AD)+np.einsum('pli,pki->pkl',g,dg@Pmat));out[a]+=np.einsum('p,pk->k',W,v[k,:,None]*d_rho+np.einsum('pl,pkl->pk',dg_xc[k],d_dr))
 return float(E),out
