"""Partial trust model for large spaces. A probe cannot return an index."""
import numpy as np
from numpy.linalg import norm
from refinement import fit,unit

def subspace(g,action,count,log,step=.003):
    n=len(g);U=[];Y=[];v=unit(g)
    if not 0<count<n:raise ValueError('require proper subspace')
    for j in range(count):
        y=action(v,step)
        U.append(v);Y.append(y)
        X=np.column_stack(U);D=np.column_stack(Y)
        T=X.T@D
        z=y-X@(X.T@y)
        z-=X@(X.T@z)
        log.append(dict(rank=len(U),skew=norm(T-T.T),complement=norm(z),u=v,Hv=y))
        if norm(z)<1e-9:break
        v=unit(z)
    return X,D

def minimum_residual(g,X,D,radius):
    """Solve min ||g + D t|| subject to ||t||<=radius, p=Xt, X'X=I."""
    if radius<=0 or norm(X.T@X-np.eye(X.shape[1]))>1e-8:raise ValueError('metric')
    U,s,V=np.linalg.svd(D,full_matrices=False)
    def at(mu):
        return -V.T@np.divide(s*(U.T@g),s*s+mu,out=np.zeros_like(s),where=s*s+mu>1e-28)
    lo=0.;hi=0.
    if norm(at(0))>radius:
        hi=max(norm(D.T@g)/radius,1e-20)
        for _ in range(70):
            m=.5*(lo+hi)
            if norm(at(m))>radius:lo=m
            else:hi=m
    t=at(hi)
    return X@t,g+D@t,hi

def comparison(g,X,D,radius):
    P=np.eye(len(g))*.25
    H,detail=fit(P,X,D,np.ones(X.shape[1]),1e-8)
    p,r,mu=minimum_residual(g,X,D,radius)
    q,b,_=minimum_residual(g,np.eye(len(g)),H,radius)
    return dict(step=p,prediction=r,mu=mu,unrestricted=q,unrestricted_prediction=b,
                outside=norm(q-X@(X.T@q)),detail=detail)
