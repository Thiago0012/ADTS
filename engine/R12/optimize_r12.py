"""Recharted molecular minimum search with bounded steps, negative curvature escape.
Retains original basin identity as independent diagnostic, never calls a stationary saddle a minimum.
"""
import numpy as np
from scipy.optimize import minimize
from search_r9 import chart,distance
from vibrations_r12 import classify

def minimize_molecule(o,x,m,gtol=1e-5,maxcycles=8,inner=25,trust=.25):
    x=np.asarray(x,float);start=x.copy();history=[];c=None
    for cycle in range(maxcycles):
        E,g=o.eg(x);gn=np.linalg.norm(g);Q,_,_=chart(x,m)
        if hasattr(o,"optimization_cycle"):o.optimization_cycle(cycle,x,E,gn)
        if gn<=gtol:
            c,mode=classify(o,x,m,gtol)
            if c['kind']=='minimum':break
            if c['index']>0:
                zs=[x+s*a*mode for a in (.06,.15,.30) for s in (-1,1)];ev=[o.eg(z)[0] for z in zs];i=np.argmin(ev)
                if ev[i]<E-1e-12:history.append(dict(cycle=cycle,action='escape_negative_curvature',E_before=E,E_after=ev[i],gradient=float(gn)));x=zs[i];c=None;continue
            history.append(dict(cycle=cycle,action='stationary_unclassified',E=E));break
        def geom(q):return x+(Q@q).reshape(x.shape)
        def fg(q):e,g=o.eg(geom(q));return e,Q.T@g.ravel()
        bound=trust/max(1,np.sqrt(Q.shape[1]));r=minimize(fg,np.zeros(Q.shape[1]),jac=True,method='L-BFGS-B',bounds=[(-bound,bound)]*Q.shape[1],options=dict(maxiter=inner,gtol=gtol*.02,ftol=1e-15,maxls=30));y=geom(r.x);en,gg=o.eg(y)
        if en>E+1e-10:history.append(dict(cycle=cycle,action='reject_uphill'));trust*=.5;continue
        history.append(dict(cycle=cycle,action='rechart',E_before=E,E_after=en,gradient=float(np.linalg.norm(gg)),step=float(np.linalg.norm(y-x)),optimizer_success=bool(r.success)));x=y;c=None
        if np.linalg.norm(r.x)<1e-10:break
    if c is None:c,_=classify(o,x,m,gtol)
    return x,dict(success=c['kind']=='minimum',classification=c,history=history,drift_A=distance(start,x),identity_requires_review=distance(start,x)[1]>.5)
