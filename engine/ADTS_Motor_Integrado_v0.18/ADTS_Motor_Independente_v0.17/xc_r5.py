"""PBE0 and experimental LC-LDAx/PBEc; closed shell only. No fitting."""
import numpy as np
from scipy.special import erf
from lda import pbe_partials,Grid

def exchange(r,s):
 k=(3*np.pi**2*r)**(1/3);c=1/(4*k*k*r*r);u=s*c;d=1+.2195149727645171*u/.804;F=1+.804-.804/d;Fp=.2195149727645171/d**2;e0=-.75*(3/np.pi)**(1/3)*r**(1/3)
 return r*e0*F,e0*(4*F-8*Fp*u)/3,r*e0*Fp*c

def sr_fraction(b):
 # Fourier-space uniform-gas exchange hole; 8/3 integral_0^1 (1-1.5t+.5t^3)(1-exp(-b*t²))dt.
 b=np.asarray(b);f=np.empty_like(b);df=np.empty_like(b);small=b<.1;v=b[small];a=np.zeros_like(v);d=np.zeros_like(v);fac=1.
 for k in range(1,13):
  fac*=k;m=1/(2*k+1)-1.5/(2*k+2)+.5/(2*k+4);a+=(-1)**(k+1)*v**k*m/fac;d+=(-1)**(k+1)*k*v**(k-1)*m/fac
 f[small]=a*8/3;df[small]=d*8/3;v=b[~small];e=np.exp(-v);i0=np.sqrt(np.pi)/(2*np.sqrt(v))*erf(np.sqrt(v));i1=-np.expm1(-v)/(2*v);i2=(i0-e)/(2*v);i3=(2*i1-e)/(2*v);i5=(4*i3-e)/(2*v)
 f[~small]=1-8/3*(i0-1.5*i1+.5*i3);df[~small]=8/3*(i2-1.5*i3+.5*i5)
 return f,df

def parts(r,s,method,omega=.3,ax=.25):
 E,V,W=pbe_partials(r,s);ex,vx,wx=exchange(r,s)
 if method=='pbe0':return E-ax*ex,V-ax*vx,W-ax*wx
 if method=='lc-lda-pbec':
  b=(3*np.pi**2*r)**(2/3)/omega**2;f,df=sr_fraction(b);e=-.75*(3/np.pi)**(1/3)*r**(4/3)
  return E-ex+e*f,V-vx+e/r*(4*f/3+2*b*df/3),W-wx
 raise ValueError('Unknown XC')
class XCGrid(Grid):
 def __init__(self,els,x,b,order,method,omega=.3,ax=.25):
  super().__init__(els,x,b,order,'pbe');self.model=method;self.omega=omega;self.ax=ax
 def compute(self,D):
  A=self.ao;AD=A@D;rho0=np.sum(AD*A,axis=1);rho=np.maximum(rho0,1e-20);dr=2*np.sum(self.dao*AD[None,:,:],axis=2);sigma=np.sum(dr**2,axis=0);e,v,vs=parts(rho,sigma,self.model,self.omega,self.ax);M=A.T@((self.w*v)[:,None]*A)
  for k in range(3):
   T=self.dao[k].T@((self.w*2*vs*dr[k])[:,None]*A);M+=T+T.T
  return float(self.w@e),M,float(self.w@rho0)
