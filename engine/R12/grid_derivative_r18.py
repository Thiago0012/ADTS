"""Analytical nuclear derivative of atom-centered Becke quadrature, including moving grid.
No density response required for variational stationary KS energy; Pulay handled separately.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from xc_r5 import parts
from lda import pbe_partials

from grid_kernel_r17 import prepare_ao_hessian
from grid_r18 import nodes

def ao_all(p,x,b):
    return prepare_ao_hessian(p,x,*b)

def grid_gradient(x,b,D,order,method='pbe0',omega=.3,ax=.25,spin=False,block=128):
 x=np.asarray(x);N=len(x);pts,weight=nodes(order);A=b[0];out=np.zeros_like(x);E=0.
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
   # AO-local nuclear force contraction: each AO moves with its center,
   # every integration point moves with its owner. Reuse G_l @ P once per spin.
   qao=np.zeros((len(A),3))
   for k,(Pmat,AD) in enumerate(zip(densities,ads)):
    gd=[g[:,l,:]@Pmat for l in range(3)]
    for axis in range(3):
     val=(v[k]*W)[:,None]*g[:,axis,:]*AD
     for l in range(3):
      val+=(W*dg_xc[k,:,l])[:,None]*(h[:,axis,l,:]*AD+g[:,axis,:]*gd[l])
     qao[:,axis]+=2*val.sum(axis=0)
   out[own]+=qao.sum(axis=0);np.add.at(out,A,-qao)
 return float(E),out
