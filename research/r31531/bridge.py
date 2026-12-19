"""One immutable PES, moving mass-orthogonal frames. No foreign certificates."""
import numpy as np
from numpy.linalg import norm
from freq_r314 import chart
from optts_r314 import ReducedOracle
from refinement import solve

def optimize(s,o,x,Q,axis,events):
    policy=s.policy
    state=None
    # Noise scale used for model weighting only. A residual is not an error bound.
    eta=float(np.clip(s.native.cfg.get('scf_residual_tol',1e-8),1e-10,1e-8))
    remaining=min(60,policy.maxiter)
    for epoch in range(5):
        red=ReducedOracle(o,x,Q)
        def limit(p):
            return p*min(1.,.20/max(1e-30,norm((Q@p).reshape(x.shape),axis=1).max()))
        def ready(q):
            return norm(o.eg(red.unpack(q))[1])<=policy.gtol
        def verify(q):
            return s.certify(red.unpack(q),o)
        start=len(events)
        a=solve(red,np.zeros(Q.shape[1]),events,verify,axis=axis,state=state,
                limit=limit,ready=ready,chart_radius=.45,maxiter=remaining,
                gtol=policy.gtol,ctol=policy.ctol,h=policy.h,eta=eta)
        y=red.unpack(a['z'])
        if a['status']!='rebase':return a,y
        remaining-=sum(i['action'] in ('trial','escape','probe','domain') for i in events[start:])
        if remaining<=0:break
        frame=chart(y,s.m)
        if frame.geometry_status=='near_linear_ambiguous':return dict(status='rank_ambiguous'),y
        new=frame.Q
        state,T,sv=a['state'].move(a['z'],new.T@((s.s**2)[:,None]*Q))
        axis=T@a['v'] if T is not None and a['v'] is not None else None
        events.append(dict(action='transport',calls=s.calls,epoch=epoch,x=y,sv=sv,
                           kept=state is not None,pairs=len(state.pairs) if state else 0))
        Q=new;x=y
    return dict(status='epoch_limit'),y
