"""Experimental linear-response pilot only. No promotion into the SCF path."""
import numpy as np
from numpy.linalg import norm
from scipy.linalg import cho_factor,cho_solve

def precondition(B,owners,kind):
    if kind=='diagonal':
        d=B.diagonal()
        if np.min(d)<=0:raise ValueError('invalid Jacobi diagonal')
        return lambda v:v/d
    if kind!='atomic':raise ValueError('unknown preconditioner')
    blocks=[]
    for k in np.unique(owners):
        ids=np.flatnonzero(owners==k)
        blocks.append((ids,cho_factor(B[np.ix_(ids,ids)],lower=True)))
    def apply(v):
        out=np.empty_like(v)
        for ids,F in blocks:out[ids]=cho_solve(F,v[ids],check_finite=False)
        return out
    return apply

def bounds(f,residual,lower,y_norm,du_norm,dB_bound):
    if not (0<=f<=1 and lower>0 and np.isfinite(lower)):raise ValueError('missing SPD bound')
    eta=residual/lower
    energy=.5*f*residual*eta
    grad=f*((du_norm+dB_bound*(y_norm+eta))*eta+.5*dB_bound*eta**2)
    return energy,grad,eta

def pcg(B,u,apply,f,lower,du_norm,dB_bound,b,*,etol=1e-12,gtol=1e-10):
    """Check original residual on exposed nodes. Restart on loss of recurrence accuracy."""
    if min(etol,gtol)<=0:raise ValueError('invalid tolerance')
    y=np.zeros_like(u)
    r=u.copy()
    p=None
    trace=[]
    for i in range(4*len(u)+1):
        if norm(r)<=1e-10:
            true=u-B@y
            err=norm(true)
            physical=norm(np.divide(true,b,out=np.zeros_like(true),where=b>0))
            de,dg,eta=bounds(f,err,lower,norm(y),du_norm,dB_bound)
            trace.append(dict(it=i,norm=err,physical=physical,eta=eta,dE=de,dg=dg))
            if max(err,physical)<=1e-10 and de<=etol and dg<=gtol:return y,trace
            if norm(true-r)>.1*err:
                p=None
                r=true
        z=apply(r)
        rz=r@z
        p=z if p is None else z+(rz/last)*p
        Bp=B@p
        v=p@Bp
        if not np.isfinite(rz+v) or min(rz,v)<=0:raise ArithmeticError('PCG lost definiteness')
        alpha=rz/v
        y+=alpha*p
        r-=alpha*Bp
        last=rz
    raise ArithmeticError('PCG budget exhausted')
