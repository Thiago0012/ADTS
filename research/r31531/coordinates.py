"""Convert a local Taylor model or stored endpoint samples to a Q02.1
nonlinear chart without omitting the gradient connection off stationarity.
The optimizer normally stores the samples in affine mass coordinates.
"""
import numpy as np
from numpy.linalg import solve,svd,norm
from refinement import State,sym

def local_gradient(chart,q,g):
    eta,J,_=chart.evaluate(q)
    s=svd(J,compute_uv=False)
    if s[-1]<.5 or s[0]>2. or s[0]/s[-1]>3:
        raise ValueError('unreliable internal coordinate change')
    return eta,J,solve(J.T,g)

def model(chart,q,g,H):
    eta,J,b=local_gradient(chart,q,g)
    K=chart.connection(q,b)
    L=solve(J.T,H-K)
    return eta,b,sym(solve(J.T,L.T).T)

def memory(chart,q,g,H,endpoints,noise):
    """endpoints: (q0,g0,q1,g1), all in the same original affine frame.
    Raw endpoints are required. An isolated gradient difference cannot provide
    both transformation matrices away from a stationary point.
    """
    eta,b,P=model(chart,q,g,H)
    state=State(eta,P,noise=2*noise)
    for u,h,v,k in endpoints:
        try:
            a,_,ga=local_gradient(chart,u,h)
            z,_,gz=local_gradient(chart,v,k)
        except (ValueError,np.linalg.LinAlgError):continue
        if max(norm(a-eta),norm(z-eta))<=.35:state.add((a+z)/2,z-a,gz-ga)
    return state,b
