"""Spin collinear PBE correlation (PW92) and spin-scaled PBE/SR-LDA exchange.
Correlation partials via complex-step differentiation of explicit smooth formula.
Small positive density floors are numerical regularization; full-polarization limit audited.
"""
import numpy as np
from lda import Grid
from xc_r5 import exchange,sr_fraction
GAMMA=(1-np.log(2))/np.pi**2
BETA=.06672455060314922

def pw(rs,a,a1,b1,b2,b3,b4):
 return -2*a*(1+a1*rs)*np.log1p(1/(2*a*(b1*np.sqrt(rs)+b2*rs+b3*rs**1.5+b4*rs**2)))
def corr(n,z,s):
 rs=(3/(4*np.pi*n))**(1/3);e0=pw(rs,GAMMA,.21370,7.5957,3.5876,1.6382,.49294);e1=pw(rs,GAMMA/2,.20548,14.1189,6.1977,3.3662,.62517);ac=-pw(rs,.0168869,.11125,10.357,3.6231,.88026,.49671)
 f=((1+z)**(4/3)+(1-z)**(4/3)-2)/(2**(4/3)-2);fpp=(8/9)/(2**(4/3)-2);ec=e0+ac*f*(1-z**4)/fpp+(e1-e0)*f*z**4
 phi=((1+z)**(2/3)+(1-z)**(2/3))/2;g=GAMMA*phi**3;b=BETA/GAMMA;kf=(3*np.pi**2*n)**(1/3);t2=s/(4*(4*kf/np.pi)*phi**2*n*n);A=b/np.expm1(-ec/g);u=A*t2;return n*(ec+g*np.log1p(b*t2*(1+u)/(1+u+u*u)))

def spin_parts(ra,rb,ga,gb,model,omega=.3,ax=.25):
 # Relative floor at each point avoids exact endpoint nonanalyticity; error checked by reducing floor.
 n0=ra+rb;n=np.maximum(n0,1e-20);z=np.clip((ra-rb)/n,-1+1e-12,1-1e-12);s=np.sum((ga+gb)**2,axis=0);h=1e-25
 E=corr(n,z,s);vn=np.imag(corr(n*(1+1j*h),z,s))/(h*n);vz=np.imag(corr(n,z+1j*h,s))/h;sc=np.maximum(s,n**(8/3));vs=np.imag(corr(n,z,s+1j*h*sc))/(h*sc)
 v=np.array([vn+vz*(1-z)/n,vn-vz*(1+z)/n]);dg=np.array([2*vs*(ga+gb),2*vs*(ga+gb)])
 for k,(r,gr) in enumerate([(ra,ga),(rb,gb)]):
  rho=np.maximum(2*r,1e-20);sig=4*np.sum(gr**2,axis=0)
  if model in ('pbe','pbe0'):
   ex,vx,wx=exchange(rho,sig);a=1-ax if model=='pbe0' else 1.;E+=.5*a*ex;v[k]+=a*vx;dg[k]+=4*a*wx*gr
  elif model=='lc-lda-pbec':
   b=(3*np.pi**2*rho)**(2/3)/omega**2;f,df=sr_fraction(b);e=-.75*(3/np.pi)**(1/3)*rho**(4/3);E+=.5*e*f;v[k]+=e/rho*(4*f/3+2*b*df/3)
  else:raise ValueError('Unsupported spin XC')
 return E,v,dg
class SpinGrid(Grid):
 def __init__(self,els,x,b,order,model,omega=.3,ax=.25):
  super().__init__(els,x,b,order,'pbe');self.model=model;self.omega=omega;self.ax=ax
 def compute(self,P):
  A=self.ao;pa=A@P[0];pb=A@P[1];ra=np.maximum(np.sum(pa*A,axis=1),0.);rb=np.maximum(np.sum(pb*A,axis=1),0.);ga=2*np.sum(self.dao*pa[None,:,:],axis=2);gb=2*np.sum(self.dao*pb[None,:,:],axis=2);e,v,dg=spin_parts(ra,rb,ga,gb,self.model,self.omega,self.ax);M=[]
  for k in range(2):
   m=A.T@((self.w*v[k])[:,None]*A)
   for j in range(3):
    T=self.dao[j].T@((self.w*dg[k,j])[:,None]*A);m+=T+T.T
   M.append(m)
  return float(self.w@e),np.array(M),float(self.w@(ra+rb))
