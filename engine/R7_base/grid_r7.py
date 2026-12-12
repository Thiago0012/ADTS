"""Blocked Becke quadrature with the unchanged R5 XC expressions. AO batches on demand."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from lda import pbe_partials,xc
from xc_r5 import parts
from spin_xc_r5 import spin_parts
class BlockGrid:
    def __init__(self,els,x,b,order,method,omega=.3,ax=.25,spin=False,res=None):
        if len(order)!=3 or any(int(v)!=v or v<4 for v in order):raise ValueError('Invalid grid')
        self.x=x;self.b=b;self.method=method;self.omega=omega;self.ax=ax;self.spin=spin;self.res=res
        nr,nt,nphi=order;u,w=leggauss(nr);t=(u+1)/2;rad=t/(1-t);rw=w/2*rad**2/(1-t)**2;c,cw=leggauss(nt);phi=np.arange(nphi)*2*np.pi/nphi
        ang=np.stack(np.broadcast_arrays(np.sqrt(1-c[:,None]**2)*np.cos(phi),np.sqrt(1-c[:,None]**2)*np.sin(phi),c[:,None]+0*phi),axis=-1).reshape(-1,3);aw=np.repeat(cw,nphi)*2*np.pi/nphi
        self.pts=(rad[:,None,None]*ang[None,:,:]).reshape(-1,3);self.weights=(rw[:,None]*aw).ravel();self.R=np.linalg.norm(x[:,None]-x[None,:],axis=-1)
        n=len(b[0]);res.check(8*(len(self.pts)*4+res.block*(20*n+10*len(x))+50*n*n),'DFT grid blocks')
    def blocks(self):
        A,L,ex,co,ns=self.b
        for a in range(len(self.x)):
            for start in range(0,len(self.pts),self.res.block):
                p=self.pts[start:start+self.res.block]+self.x[a];weight=self.weights[start:start+len(p)];d=np.linalg.norm(p[:,None]-self.x[None,:],axis=-1)
                # Same Becke switching, log product avoids underflow on large systems.
                log=np.zeros_like(d)
                with np.errstate(divide='ignore'):
                    for i in range(len(self.x)):
                        for j in range(i):
                            mu=np.clip((d[:,i]-d[:,j])/self.R[i,j],-1,1)
                            for _ in range(3):mu=1.5*mu-.5*mu**3
                            log[:,i]+=np.log(np.clip((1-mu)/2,0,1));log[:,j]+=np.log(np.clip((1+mu)/2,0,1))
                    m=np.max(log,axis=1);P=np.exp(log-m[:,None]);w=weight*P[:,a]/P.sum(axis=1)
                if not np.isfinite(w).all():raise RuntimeError('Invalid Becke partition')
                ao=np.empty((len(p),len(A)));dao=np.empty((3,len(p),len(A)))
                for i in range(len(A)):
                    q=p-self.x[A[i]];rr=np.sum(q*q,axis=1);G=np.exp(-rr[:,None]*ex[i,:ns[i]]);r=G@co[i,:ns[i]];rd=G@(co[i,:ns[i]]*ex[i,:ns[i]]);poly=np.prod(q**L[i],axis=1);ao[:,i]=r*poly
                    for k in range(3):
                        l=L[i].copy();l[k]=max(0,l[k]-1);dao[k,:,i]=-2*q[:,k]*rd*poly+r*L[i,k]*np.prod(q**l,axis=1)
                yield w,ao,dao
    def compute(self,D):
        E=0.;M=np.zeros_like(D);ne=0.
        for w,A,G in self.blocks():
            if self.spin:
                ads=[A@p for p in D];rs=[np.maximum(np.sum(ad*A,axis=1),0.) for ad in ads];dr=[2*np.sum(G*ad[None,:,:],axis=2) for ad in ads];e,v,dg=spin_parts(*rs,*dr,self.method,self.omega,self.ax);E+=w@e;ne+=w@(rs[0]+rs[1]);
                for k in range(2):
                    M[k]+=A.T@((w*v[k])[:,None]*A)
                    for j in range(3):T=G[j].T@((w*dg[k,j])[:,None]*A);M[k]+=T+T.T
            else:
                ad=A@D;rho0=np.sum(ad*A,axis=1);rho=np.maximum(rho0,1e-20);ne+=w@rho0
                if self.method=='lda':e,v=xc(rho);e=rho*e;vs=None
                else:
                    dr=2*np.sum(G*ad[None,:,:],axis=2);sig=np.sum(dr**2,axis=0);e,v,vs=pbe_partials(rho,sig) if self.method=='pbe' else parts(rho,sig,self.method,self.omega,self.ax)
                E+=w@e;M+=A.T@((w*v)[:,None]*A)
                if vs is not None:
                    for j in range(3):T=G[j].T@((2*w*vs*dr[j])[:,None]*A);M+=T+T.T
        return float(E),M,float(ne)
