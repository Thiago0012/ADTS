"""Blocked continuum derivative using same cavity and packed AO potential as SCF."""
import numpy as np
from solvent_gradient_r5 import electron_gradient,radial_derivative
from surface_r11 import exposure_block

def explicit_gradient(els,x,b,z,field,D,n):
    if field.f==0:return field.area_G.copy()
    p=field.p;owner=field.cav.owner;w=field.w;r=field.cav.r;shift=field.cav.shift;s=field.s;f=field.f
    packed=D[field.i,field.j]*(1+(field.i!=field.j));v=field.Vn.copy();B=field.res.block
    for k in range(0,len(v),B):v[k:k+B]+=field.W[k:k+B]@packed
    q,_=field.cav.solve(-f*v);G=electron_gradient(x,*b,p,s,owner,q,D)
    for a in range(len(x)):
        delta=p-x[a];dist=np.linalg.norm(delta,axis=1);vv=(q*z[a]*radial_derivative(dist,s))[:,None]*delta/np.maximum(dist[:,None],1e-100);np.add.at(G,owner,vv);G[a]-=vv.sum(0)
    for k in range(0,len(p),B):
        stop=min(k+B,len(p));delta=p[k:stop,None]-p[None,:];dist=np.linalg.norm(delta,axis=-1);sig=np.sqrt(s[k:stop,None]**2+s[None,:]**2);vv=(q[k:stop,None]*q[None,:]/f*radial_derivative(dist,sig))[:,:,None]*delta/np.maximum(dist[:,:,None],1e-100);np.add.at(G,owner[k:stop],vv.sum(1))
    diag=1/np.sqrt(np.pi)/s+shift/r[owner]
    for k in range(0,len(p),B):
        ix=slice(k,k+B);_,dw=exposure_block(x,r,p[ix],owner[ix],field.cav.width,derivative=True);G+=np.einsum('p,pak->ak',(-.5/f*q*q*diag/w**2)[ix],dw,optimize=True)
    return G+field.area_G
