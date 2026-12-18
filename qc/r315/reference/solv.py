"""Reference variational reaction-field algebra; A and v supplied by cavity backend."""
import numpy as np
from scipy.linalg import cho_factor,cho_solve

def response(A,v,dA,dv,f):
    A,v,dA,dv=map(lambda x:np.asarray(x,float),(A,v,dA,dv))
    if not 0<=f<=1: raise ValueError('dielectric factor')
    if not all(np.isfinite(x).all() for x in (A,v,dA,dv)): raise ValueError('nonfinite')
    if not np.allclose(A,A.T,atol=1e-12,rtol=0): raise ValueError('asymmetric A')
    C=cho_factor(A); z=cho_solve(C,v)
    E=-.5*f*(v@z)
    g=f*(-dv@z+.5*np.einsum('i,kij,j->k',z,dA,z))
    return E,g,-f*z

def blend(E,g,w,dw):
    E,g,w,dw=map(np.asarray,(E,g,w,dw))
    if np.any(w<0) or not np.isclose(w.sum(),1) or not np.allclose(dw.sum(axis=0),0): raise ValueError('invalid partition')
    return w@E,w@g+E@dw
