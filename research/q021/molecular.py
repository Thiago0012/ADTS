"""Experimental fixed-frame OPTTS bridge. Session is the only certifier."""
from dataclasses import replace
import numpy as np
from numpy.linalg import norm
from freq_r314 import chart
from integrated_r314 import Session
from optts_r314 import ReducedOracle,refine
from optts_metric_r314 import search,Wilson,unit,sym

def transport(B,Q0,Q,m):
    T=Q0.T@(np.repeat(m,3)[:,None]*Q)
    sv=np.linalg.svd(T,compute_uv=False)
    if B.shape!=(len(T),len(T)) or T.shape[0]!=T.shape[1] or sv[-1]<=.85:
        raise ValueError('chart change requires fresh model')
    d,U=np.linalg.eigh(sym(np.eye(len(T))-T.T@T))
    return sym(T.T@B@T+.25*(U*np.maximum(d,0.))@U.T),sv

def exchange(x,Q,labels):
    rows=[]
    for i,j in labels:
        D=Q.reshape(*x.shape,-1)
        rows.append(unit(x[i]-x[j])@(D[i]-D[j]))
    return np.array(rows)

def recover(s,x,elements,B,variant,*,reserve,labels=(),audit=None):
    if type(s) is not Session:raise TypeError('native session required')
    p=s.policy
    if (p.gtol>1e-5 or p.ctol!=1.e-6 or p.h!=.003 or p.min_pair_bohr<.35
            or p.rigid_tol>1.e-7 or p.maxdist>4):raise ValueError('unqualified policy')
    Q=chart(x,s.m).Q;n=Q.shape[1];zero=np.zeros(n)
    if (B.shape!=(n,n) or not np.allclose(B,B.T,rtol=0,atol=1e-11)
        or not np.isfinite(B).all() or reserve<4*n or s.budget-s.calls<=reserve):
        raise ValueError('invalid prior or certification budget')
    stage=s.view(s.budget-s.calls-reserve)
    red=ReducedOracle(stage,x,Q)
    axis=None
    if labels:
        a,b=exchange(x,Q,labels);axis=unit(a-b)
    limit_dist=min(.6,p.maxdist)
    def atom(d):return np.max(norm((Q@d).reshape(x.shape),axis=1))
    def limit(d):return d*min(1.,.20/max(atom(d),1.e-30))
    def domain(q):
        z=red.unpack(q)
        return bool(norm(q)<=limit_dist+1.e-12 and min(norm(a-b) for i,a in enumerate(z) for b in z[:i])>.35)
    data={} if audit is None else audit
    data.update(seed=x,Q=Q,B0=B,axis=axis,variant=variant,history=[],reserve=reserve)
    threshold=p.gtol/(2*np.sqrt(max(s.m)))
    def verify(q):
        data['search_calls']=s.calls
        return s.certify(red.unpack(q))
    if variant=='Q02':
        r=refine(red,zero,H0=B,tangent=axis,step_limit=limit,verify=verify,
                 admissible=domain,settings=replace(p.opt(),gtol=threshold,maxdist=limit_dist))
        data.update(history=r['history'],baseline=r)
        c=r['certificate'];state=r['status']
    else:
        graph=Wilson(x,elements,labels)
        sig=graph.rows(x,Q)[-1]
        def rows(q):
            t=graph.rows(red.unpack(q),Q)
            if t[-1]!=sig:raise ValueError('internal coordinate rank change')
            return t
        def stationary(q):
            e,g=stage.eg(red.unpack(q))
            return norm(g)<=p.gtol and norm(Q.T@g.ravel())<=threshold
        r=search(red.eg,zero,B,variant=variant,radius=p.radius,maxiter=p.maxiter,
                 gtol=threshold,stationary=stationary,axis=axis,rows=rows,
                 limit=lambda q,d:limit(d),domain=domain,log=data['history'],shared_newton=True)
        state=r['status'];c=None
        if state=='candidate':
            c=verify(r['x']);state=c['kind']
        data['final_B']=r['B']
    z=red.unpack(r['x'])
    data.update(status=state,x=z,certificate=c,success=False)
    if c and c.get('kind')=='index1' and state=='index1':
        s.verify(z,c)
        data['success']=bool(c['gradient_norm']<=p.gtol and c['index']==1)
    return data
