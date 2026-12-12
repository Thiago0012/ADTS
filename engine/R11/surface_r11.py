"""Symmetric Gaussian conductor quadrature. Optional atom-specific radii/area term.
Not SMD or a general finite-dielectric boundary integral. Atomic units.
"""
import numpy as np
from scipy.special import erf
from scipy.optimize import brentq
from scipy.linalg import eigh
from functools import lru_cache
from solvent import RAD,BOHR,matrix,sphere
@lru_cache(maxsize=12)
def unit_surface(n,scheme='fibonacci'):
    if n<24: raise ValueError('surface_n >=24')
    if scheme=='lebedev':
        from scipy.integrate import lebedev_rule
        order={50:11,110:17,194:23,350:31,590:41,974:53,1454:65,2030:77,2702:89,3470:101,4334:113,5810:131}.get(n)
        if order is None:raise ValueError('Unsupported Lebedev count')
        p,weights=lebedev_rule(order);u=p.T;s=.5*np.sqrt(weights)
    elif scheme=='antipodal':
        if n%2: raise ValueError('antipodal scheme requires even n')
        j=np.arange(n//2)+.5;z=j/(n//2);phi=np.pi*(3-np.sqrt(5))*j;u=np.column_stack((np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z));u=np.vstack((u,-u))
    elif scheme=='fibonacci': u=sphere(n)
    else: raise ValueError('Unknown scheme')
    if scheme!='lebedev':s=np.full(n,.5*np.sqrt(4*np.pi/n))
    A=matrix(u,s);w,V=eigh(A);v=erf(1/(np.sqrt(2)*s));c=(V.T@v)**2
    f=lambda t:np.sum(c/(w+t))-1
    lo=-w[0]+1e-9;hi=max(1.,n);shift=brentq(f,lo,hi,xtol=1e-12)
    return u,s,shift

def geometry(x,r,n,scheme='fibonacci',width=.25,floor=1e-10):
    x=np.asarray(x,float);r=np.asarray(r,float)
    if not np.isfinite(x).all() or not np.isfinite(r).all() or np.any(r<=0) or not 0<width or not 0<floor<1:raise ValueError('invalid cavity')
    u,s,shift=unit_surface(n,scheme);p=(x[:,None,:]+r[:,None,None]*u).reshape(-1,3);owner=np.repeat(np.arange(len(x)),n);sig=(r[:,None]*s).ravel();return p,owner,sig,shift

def exposure_block(x,r,p,owner,width=.25,floor=1e-10,derivative=False):
    delta=p[:,None,:]-x[None,:,:];d=np.linalg.norm(delta,axis=-1);t=np.clip(.5+(d-r[None,:])/(2*width),0,1);v=t**3*(10-15*t+6*t*t);dv=30*t*t*(1-t)**2/(2*width);ii=np.arange(len(p));v[ii,owner]=1;dv[ii,owner]=0;raw=np.prod(v,axis=1);w=floor+(1-floor)*raw
    if not derivative:return w
    dw=np.zeros((len(p),len(x),3));prefix=np.ones_like(v);suffix=np.ones_like(v)
    if len(x)>1:prefix[:,1:]=np.cumprod(v[:,:-1],axis=1);suffix[:,:-1]=np.cumprod(v[:,1:][:,::-1],axis=1)[:,::-1]
    for a in range(len(x)):
        g=((1-floor)*prefix[:,a]*suffix[:,a]*dv[:,a])[:,None]*delta[:,a]/np.maximum(d[:,a,None],1e-100);dw[ii,owner]+=g;dw[:,a]-=g
    return w,dw

def radius_values(els,radii=None):
    rad=RAD if radii is None else {**RAD,**radii}
    return np.array([rad[e]/BOHR for e in els])

def area_energy(x,r,n,gamma,scheme='fibonacci',width=.25,block=128):
    """gamma in Eh/bohr^2 per atom; arbitrary pilot parameters, not calibrated."""
    p,owner,_,_=geometry(x,r,n,scheme,width);gamma=np.broadcast_to(np.asarray(gamma,float),(len(x),));E=0.;G=np.zeros_like(x)
    if not np.isfinite(gamma).all():raise ValueError('nonfinite gamma')
    for k in range(0,len(p),block):
        ix=slice(k,k+block);w,dw=exposure_block(x,r,p[ix],owner[ix],width,derivative=True);coef=4*unit_surface(n,scheme)[1][np.arange(k,min(k+block,len(p)))%n]**2*r[owner[ix]]**2*gamma[owner[ix]];E+=coef@w;G+=np.einsum('p,pak->ak',coef,dw)
    return float(E),G

def sphere_exact(radius,offset,eps,charge=1.):
    """Exact dielectric boundary for charge inside isolated spherical cavity.
    Infinite multipole expansion; not a molecular cavity correction."""
    if not 0<=offset<radius or eps<1:raise ValueError('invalid sphere')
    l=np.arange(10000,dtype=float);f=np.ones_like(l) if np.isinf(eps) else (eps-1)*(l+1)/(l+eps*(l+1));terms=f*(offset/radius)**(2*l);return float(-charge**2/(2*radius)*terms.sum())
