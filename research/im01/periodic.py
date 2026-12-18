"""Periodic model refresh in a single mass chart, Q02.1 AB and Q01 unchanged."""
import numpy as np
from numpy.linalg import norm
from optts_metric_r314 import Wilson,search
from optts_r314 import ReducedOracle,full_hessian,BudgetExhausted

def periodic(s,x,Q,H,interval):
    n=Q.shape[1];p=s.policy
    reserve=4*n+12;stage=s.view(s.budget-s.calls-reserve)
    red=ReducedOracle(stage,x,Q)
    graph=Wilson(x,s.native.els)
    signature=graph.rows(x,Q)[-1]
    def rows(q):
        row=graph.rows(red.unpack(q),Q)
        if row[-1]!=signature:raise ValueError('primitive change')
        return row
    def limit(q,d):
        return d*min(1.,.20/max(norm((Q@d).reshape(x.shape),axis=1).max(),1.e-30))
    def domain(q):
        y=red.unpack(q)
        return norm(q)<=min(.6,p.maxdist)+1e-12 and min(norm(a-b) for i,a in enumerate(y) for b in y[:i])>.35
    tol=p.gtol/(2*np.sqrt(max(s.m)))
    def stationary(q):
        _,g=stage.eg(red.unpack(q))
        return norm(g)<=p.gtol and norm(Q.T@g.ravel())<=tol
    q=np.zeros(n);hist=[];refresh=[];radius=p.radius
    info=dict(history=hist,refreshes=refresh,Q=Q,seed=x,B0=H,interval=interval)
    try:
        while len(hist)<p.maxiter:
            offset=len(hist)
            r=search(red.eg,q,H,variant='AB',radius=radius,maxiter=min(interval,p.maxiter-offset),
                     gtol=tol,stationary=stationary,rows=rows,limit=limit,domain=domain,shared_newton=True)
            for row in r['history']:
                row['iteration']+=offset;hist.append(row)
            q=r['x'];y=red.unpack(q)
            info.update(status=r['status'],x=y)
            if r['status']=='candidate':
                c=s.certify(y);info.update(certificate=c,status=c['kind'])
                if c['kind']=='index1':s.verify(y,c)
                break
            if r['status']!='iteration_limit' or len(hist)>=p.maxiter:break
            if not any(t['accepted'] for t in hist[offset:]):
                info.update(status='refresh_stagnation');break
            H,asym=full_hessian(red,q,p.h)
            refresh.append(dict(iteration=len(hist),q=q,H=H,asymmetry=asym))
            if asym>1e-5:
                info.update(status='unresolved_prior');break
            radius=min(p.radius,hist[-1]['radius'])
    except BudgetExhausted:info['status']='budget_exhausted'
    return info
