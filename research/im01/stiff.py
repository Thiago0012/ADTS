"""Bordered solve for stiff normalized-gradient steps. No change to PES data."""
import numpy as np
from numpy.linalg import norm
def ward(B,x,m,g):
    """Replace only the rigid blocks of the numerical preconditioner.
    g is the full mass-weighted gradient, never projected for the IRC.
    """
    z=x-np.average(x,axis=0,weights=m);s=np.repeat(np.sqrt(m),3)
    T=s[:,None]*np.tile(np.eye(3),(len(m),1))/np.sqrt(sum(m))
    R=s[:,None]*np.column_stack([np.cross(a,z).ravel() for a in np.eye(3)])
    U,w,Vt=np.linalg.svd(R,full_matrices=False)
    if w[-1]<1e-4*w[0]:return B
    G=np.column_stack([np.cross(a,g.reshape(-1,3)).ravel() for a in np.eye(3)])
    L=np.column_stack((T,U));K=np.column_stack((np.zeros_like(T),(G@Vt.T)/w))
    P=np.eye(len(B))-L@L.T
    A=P@B@P+K@L.T+L@K.T-L@(L.T@K)@L.T
    return (A+A.T)*.5

def bordered(B,w,g,length):
    """Newton correction for g + lambda*w=0 and ||w||=length."""
    d=norm(w);n=len(w);lam=norm(g)/length
    if d<.1*length:raise ValueError('vanishing chord')
    M=np.empty((n+1,n+1))
    M[:n,:n]=B+lam*np.eye(n);M[n,n]=0.
    M[:n,n]=M[n,:n]=w/d
    if np.linalg.cond(M)>1.e8:raise ValueError('ill-conditioned border')
    return np.linalg.solve(M,np.r_[g+lam*w,.5*(d-length)*(1+length/d)])[:-1]
