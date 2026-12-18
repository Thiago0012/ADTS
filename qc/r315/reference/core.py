"""Reference only: full-rank symmetric orthogonalization, no SCF driver."""
import numpy as np
from scipy.linalg import eigh

def orthogonalizer(S, rank_floor=1e-10, metric_tol=1e-10):
    S=np.asarray(S,dtype=float)
    if S.ndim!=2 or S.shape[0]!=S.shape[1] or not np.isfinite(S).all(): raise ValueError('invalid overlap')
    if np.linalg.norm(S-S.T,2)>1e-12*max(1,np.linalg.norm(S,2)): raise ValueError('asymmetric overlap')
    S=(S+S.T)/2
    for driver in ('evd','ev'):
        d,U=eigh(S,driver=driver)
        if d[0]<=rank_floor*d[-1] or d[-1]<=0: raise ValueError('rank policy required; no silent truncation')
        X=(U*d**-.5)@U.T
        err=np.linalg.norm(X.T@S@X-np.eye(len(S)),2)
        if err<=metric_tol: return X,dict(driver=driver,metric_error=err,condition=d[-1]/d[0],minimum=d[0])
    raise ArithmeticError('orthogonalization not qualified')
