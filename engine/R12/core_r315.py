"""R31.5.1 explicit, fixed full-rank metric policy. No hidden fallback."""
import time
import numpy as np
from scipy.linalg import eigh
from numpy.linalg import norm

def orthogonalize(S, driver):
    if driver not in ('evr','evd','ev'):
        raise ValueError('Unknown overlap driver')
    S=np.asarray(S,float)
    if S.ndim!=2 or not len(S) or S.shape[0]!=S.shape[1] or not np.isfinite(S).all():
        raise ValueError('Invalid overlap')
    if norm(S-S.T,2)>1e-12*max(1.,norm(S,2)):
        raise ValueError('Asymmetric overlap')
    start=time.perf_counter()
    s,U=eigh(S,driver=driver)
    elapsed=time.perf_counter()-start
    diag=dict(driver=driver,seconds=elapsed,eigenvalues=s.tolist(),dimension=len(s),
              condition=float(s[-1]/s[0]) if s[0]>0 else None,rank_policy='full_abs_1e-8_rel_1e-10',
              rank=int(np.sum((s>=1e-8)&(s>1e-10*s[-1]))))
    if diag['rank']!=len(s):
        raise ValueError('Overlap rank rejected',diag)
    X=(U/np.sqrt(s))@U.T
    delta=X.T@S@X-np.eye(len(s))
    diag.update(metric_2=float(norm(delta,2)),metric_fro=float(norm(delta)))
    if not np.isfinite(diag['metric_2']) or diag['metric_2']>1.e-10:
        raise ArithmeticError('Metric rejected',diag)
    return s,X,diag

def audit(S,X,P,F,C,eps,occ,err):
    R=F@P@S-S@P@F
    spin=[]
    for c,e,f,p,n in zip(C,eps,F,P,occ):
        spin.append(dict(occupied=int(n),orth=float(norm(c.T@S@c-np.eye(len(c)),2)),
                         generalized=float(norm(f@c-(S@c)*e)),
                         idem=float(norm(p@S@p-p)),trace=float(np.sum(p*S))))
    d=P.sum(0)
    a=dict(raw_spin_fro=float(norm(R)),transformed_spin_fro=float(norm(err)),spins=spin,
           trace=float(np.sum(d*S)),electrons=int(sum(occ)))
    if occ[0]==occ[1] and np.array_equal(P[0],P[1]):
        a.update(rhf_idempotency=float(norm(d@S@d-2*d)),
                 rhf_raw=float(norm(R.sum(0))),rhf_transformed=float(norm(X.T@R.sum(0)@X)))
    return a
