"""R11: recover alternative channels from transverse unstable modes; all results retained.
Finite exploration, no global completeness assertion. Generic E/g in one metric chart.
"""
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import minimize
from pes_r12 import trace
from molecular_math_r21 import local,curvature_model

def transverse_seeds(eg,x,tangent,amplitudes=(.15,.35,.65),ctol=1e-6):
    x=np.asarray(x,float);t=np.asarray(tangent,float);t=t/np.linalg.norm(t);W=null_space(t[None,:]);
    if W.shape[1]==0:return [],dict(eigenvalues=[],threshold=ctol,scope='no transverse dimension')
    def ew(q):
        E,g=eg(x+W@q);return E,W.T@g
    H,v,audit=curvature_model(ew,np.zeros(W.shape[1]),np.eye(W.shape[1])*.25,np.ones(W.shape[1]),max_modes=6);err=audit['ritz_residual'];w,V=np.linalg.eigh(H);cut=max(ctol,2*err);out=[]
    for i in np.flatnonzero(w<-cut):
        d=W@V[:,i]
        for a in amplitudes:
            for sign in (-1,1):
                z=x+sign*a*d
                def fg(q):
                    E,g=eg(z+W@q);return E,W.T@g
                # Bounded perpendicular relaxation; final TS certification is independent.
                r=minimize(fg,np.zeros(W.shape[1]),jac=True,method='L-BFGS-B',bounds=[(-a,a)]*W.shape[1],options=dict(gtol=1e-8,ftol=1e-14,maxiter=60));q=z+W@r.x;E,g=eg(q);out.append(dict(x=q.tolist(),E=E,gradient=float(np.linalg.norm(g)),source='transverse_instability',mode=int(i),amplitude=a,sign=sign,lambda_transverse=float(w[i]),step_error=float(err)))
    return out,dict(eigenvalues=w.tolist(),threshold=float(cut),scope='approximate transverse curvature; not a certificate',curvature_audit=audit)

def discover(eg,a,b,offsets=(),memory=(),mesh=13,limit=12,gtol=1e-6,maxiter=40,relax=True,on_progress=None,refine_options=None):
    a,b=np.asarray(a,float),np.asarray(b,float);t=b-a;t/=np.linalg.norm(t);paths=[];queue=[];runs=[];roots=[];split=[];processed=[]
    for label,off in [('linear',np.zeros_like(a)),*offsets]:
        tr=trace(eg,a,b,off,initial=3,max_samples=mesh,etol=2e-4,dtol=.125,relax=relax,gtol=gtol*2,on_sample=(lambda s:on_progress('sample',label,s)) if on_progress else None);paths.append(dict(label=label,**tr));queue.extend(dict(p,path=label) for p in tr['peaks'])
        if on_progress:on_progress('trace',label,paths[-1])
    for label,x in memory:
        e,g=eg(x);queue.append(dict(x=np.asarray(x).tolist(),E=e,gradient=float(np.linalg.norm(g)),source='memory',path=label))
    # round-robin source, then preserve high and low energy; no claim about global optimum
    init=[]
    for p in paths:
        v=[s for s in queue if s['path']==p['label']]
        if v:init.append(min(v,key=lambda s:s['gradient']))
    queue=init+sorted(queue,key=lambda s:s['gradient'])+sorted(queue,key=lambda s:-s['E'])
    while queue and len(runs)<limit:
        p=queue.pop(0);x=np.array(p['x']);
        if any(np.linalg.norm(x-y)<.015 for y in processed):continue
        processed.append(x)
        if on_progress:on_progress('refine_begin',p['path'],p)
        r=local(eg,x,kind="index1",tangent=t,gtol=gtol,maxiter=maxiter,**(refine_options or {}));z=np.array(r['x']);c=dict(kind="provisional_index1" if r["status"]=="gradient_converged" and r["model_index_not_certificate"]==1 else "unconfirmed",E=r["E"],gradient_norm=r["gradient_norm"],stationary=False);r["classification"]=c;runs.append(dict(seed=p,refiner=r))
        if on_progress:on_progress('refine_done',p['path'],runs[-1])
        if c['kind']=='provisional_index1' and all(np.linalg.norm(z-y)>.015 for y in roots):roots.append(z)
        # A negative transverse mode can indicate a missed channel even before stationarity.
        # Do not split accepted index-one candidates; may generate duplicates, retain evidence.
        if c['kind']!='provisional_index1' and all(np.linalg.norm(z-np.array(s['x']))>.04 for s in split):
            seeds,diag=transverse_seeds(eg,z,t);split.append(dict(x=z.tolist(),**diag,n_seeds=len(seeds)));queue=sorted(seeds,key=lambda s:s['gradient'])+queue
    return dict(paths=paths,runs=runs,roots=[r.tolist() for r in roots],splits=split,pending=queue,limit=limit,scope='sampled channels only')
