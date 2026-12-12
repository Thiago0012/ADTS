"""Restricted LDA: Dirac exchange and PZ81 unpolarized correlation."""
import numpy as np
from numpy.polynomial.legendre import leggauss
class Grid:
 def __init__(self,els,x,b,order,method="lda"):
  self.method=method
  nr,nt,np_=order;u,w=leggauss(nr);t=(u+1)/2;rad=t/(1-t);rw=w/2*rad**2/(1-t)**2
  c,cw=leggauss(nt);phi=np.arange(np_)*2*np.pi/np_;ang=np.stack(np.broadcast_arrays(np.sqrt(1-c[:,None]**2)*np.cos(phi),np.sqrt(1-c[:,None]**2)*np.sin(phi),c[:,None]+0*phi),axis=-1).reshape(-1,3);aw=np.repeat(cw,np_)*2*np.pi/np_
  pts=(rad[:,None,None]*ang[None,:,:]).reshape(-1,3);weight=(rw[:,None]*aw).ravel();X=[];W=[];R=np.linalg.norm(x[:,None]-x[None,:],axis=-1)
  for a in range(len(x)):
   p=pts+x[a];d=np.linalg.norm(p[:,None]-x[None,:],axis=-1);P=np.ones_like(d)
   for i in range(len(x)):
    for j in range(i):
     mu=np.clip((d[:,i]-d[:,j])/R[i,j],-1,1)
     for _ in range(3):mu=1.5*mu-.5*mu**3
     P[:,i]*=(1-mu)/2;P[:,j]*=(1+mu)/2
   f=P[:,a]/P.sum(axis=1);X.append(p);W.append(weight*f)
  p=np.concatenate(X);self.w=np.concatenate(W);A,L,ex,co,ns=b;V=[]
  DV=[]
  for i in range(len(A)):
   d=p-x[A[i]];rr=np.sum(d*d,axis=1);G=np.exp(-rr[:,None]*ex[i,:ns[i]]);rad=G@co[i,:ns[i]];poly=np.prod(d**L[i],axis=1);V.append(rad*poly)
   if method=='pbe':
    grad=[];rd=G@(co[i,:ns[i]]*ex[i,:ns[i]])
    for k in range(3):
     l=L[i].copy();l[k]=max(0,l[k]-1);grad.append(-2*d[:,k]*rd*poly+rad*L[i,k]*np.prod(d**l,axis=1))
    DV.append(grad)
  self.ao=np.array(V).T.copy();self.dao=np.array(DV).transpose(1,2,0).copy() if method=='pbe' else None
 def compute(self,D):
  A=self.ao;AD=A@D;rho0=np.sum(AD*A,axis=1);rho=np.maximum(rho0,1e-20)
  if self.method=='lda':
   exc,v=xc(rho);energy=rho*exc;M=A.T@((self.w*v)[:,None]*A)
  else:
   dr=2*np.sum(self.dao*AD[None,:,:],axis=2);sigma=np.sum(dr**2,axis=0);energy,v,vs=pbe_partials(rho,sigma);M=A.T@((self.w*v)[:,None]*A)
   for k in range(3):
    T=self.dao[k].T@((self.w*2*vs*dr[k])[:,None]*A);M+=T+T.T
  return float(np.dot(self.w,energy)),M,float(np.dot(self.w,rho0))
def pbe_density(rho,sigma):
 kf=(3*np.pi**2*rho)**(1/3);rs=(3/(4*np.pi*rho))**(1/3);s2=sigma/(4*kf*kf*rho*rho);kap=.804;mu=.2195149727645171
 ex=-.75*(3/np.pi)**(1/3)*rho**(1/3)*(1+kap-kap/(1+mu*s2/kap))
 gamma=(1-np.log(2))/np.pi**2;beta=.06672455060314922;ec=-2*gamma*(1+.21370*rs)*np.log1p(1/(2*gamma*(7.5957*np.sqrt(rs)+3.5876*rs+1.6382*rs**1.5+.49294*rs**2)))
 t2=sigma/(4*(4*kf/np.pi)*rho*rho);A=(beta/gamma)/np.expm1(-ec/gamma);u=A*t2;H=gamma*np.log1p(beta/gamma*t2*(1+u)/(1+u+u*u))
 return rho*(ex+ec+H)
def xc(rho):
 rs=(3/(4*np.pi*rho))**(1/3);ex=-.75*(3/np.pi)**(1/3)*rho**(1/3);vx=4*ex/3
 a,b,c,d=.0311,-.048,.0020,-.0116;gamma,b1,b2=-.1423,1.0529,.3334
 den=1+b1*np.sqrt(rs)+b2*rs;ec=np.where(rs<1,a*np.log(rs)+b+c*rs*np.log(rs)+d*rs,gamma/den);der=np.where(rs<1,a/rs+c*(np.log(rs)+1)+d,-gamma*(b1/(2*np.sqrt(rs))+b2)/den**2)
 return ex+ec,vx+ec-rs*der/3

def pbe_partials(rho,sigma):
 kf=(3*np.pi**2*rho)**(1/3);rs=(3/(4*np.pi*rho))**(1/3);scoef=1/(4*kf*kf*rho*rho);s2=sigma*scoef;kap=.804;mu=.2195149727645171;den=1+mu*s2/kap;F=1+kap-kap/den;dF=mu/den**2;ex0=-.75*(3/np.pi)**(1/3)*rho**(1/3);ex=ex0*F;ex_r=ex0/(3*rho)*(F-8*dF*s2);ex_s=ex0*dF*scoef
 gamma=(1-np.log(2))/np.pi**2;beta=.06672455060314922;b=beta/gamma;Q=2*gamma*(7.5957*np.sqrt(rs)+3.5876*rs+1.6382*rs**1.5+.49294*rs**2);dQ=2*gamma*(7.5957/(2*np.sqrt(rs))+3.5876+1.5*1.6382*np.sqrt(rs)+2*.49294*rs);ec=-2*gamma*(1+.21370*rs)*np.log1p(1/Q);ec_rs=-2*gamma*(.21370*np.log1p(1/Q)-(1+.21370*rs)*dQ/(Q*(Q+1)));ec_r=-ec_rs*rs/(3*rho)
 tcoef=1/(4*(4*kf/np.pi)*rho*rho);t2=sigma*tcoef;A=b/np.expm1(-ec/gamma);Ar=A*(1+A/b)*ec_r/gamma;u=A*t2;den=1+u+u*u;f=(1+u)/den;df=-u*(2+u)/den**2;V=b*t2*f;H=gamma*np.log1p(V);H_t=gamma*b*(f+t2*df*A)/(1+V);H_A=gamma*b*t2*t2*df/(1+V);H_r=H_t*(-7*t2/(3*rho))+H_A*Ar;H_s=H_t*tcoef
 e=ex+ec+H;return rho*e,e+rho*(ex_r+ec_r+H_r),rho*(ex_s+H_s)
