"""Local trust-region molecular math. Coordinates in bohr, energies Eh.
No global coverage or electronic-stability guarantee. Curvature models guide steps only.
Independent final nuclear certification is in vibrations_r21.
"""
import numpy as np
from scipy.linalg import null_space
from search_r9 import chart, distance


def pair_metric(x, Q):
    """Positive pair-stretch preconditioner in the projected mass-weighted chart.
    Not a force field, not an energy contribution. All pairs keep fragment motion.
    """
    x=np.asarray(x);d=Q.shape[1];H=.06*np.eye(d)
    for i in range(len(x)):
        for j in range(i):
            r=x[i]-x[j];l=np.linalg.norm(r)
            if l<.15:raise ValueError('Overlapping atoms in molecular chart')
            b=(r/l)@(Q[3*i:3*i+3]-Q[3*j:3*j+3]);w=.65*np.exp(-.7*max(0.,l-1.5))
            H+=w*np.outer(b,b)
    return H


def bounded_step(H,g,radius,shift_floor=1e-4):
    """Solve convex trust-region quadratic via spectral shift (secular equation)."""
    w,V=np.linalg.eigh((H+H.T)/2);w=np.maximum(w,shift_floor);z=V.T@g
    step=lambda shift: -V@(z/(w+shift))
    p=step(0.)
    if np.linalg.norm(p)<=radius:return p
    lo=0.;hi=max(1.,np.linalg.norm(g)/radius)
    for _ in range(65):
        mid=(lo+hi)/2
        if np.linalg.norm(step(mid))>radius:lo=mid
        else:hi=mid
    return step(hi)


def psb(H,s,y):
    ss=s@s
    if ss<1e-24:return H.copy()
    r=y-H@s;A=H+(np.outer(r,s)+np.outer(s,r))/ss-(r@s)*np.outer(s,s)/ss**2
    return (A+A.T)/2


def bofill(H,s,y):
    r=y-H@s;ss=s@s;rr=r@r;rs=r@s
    if ss<1e-24 or rr<1e-24:return H.copy()
    phi=float(np.clip(rs*rs/(ss*rr),0.,1.));A=psb(H,s,y)
    # Bofill interpolation preserves the secant equation and limits the SR1 singularity.
    if abs(rs)>1e-14*np.sqrt(ss*rr):A=(1-phi)*A+phi*(H+np.outer(r,r)/rs)
    return (A+A.T)/2


def damped_bfgs(H,s,y):
    Bs=H@s;sBs=s@Bs;sy=s@y
    if sBs<=1e-20:return H.copy()
    if sy<.2*sBs:
        a=.8*sBs/(sBs-sy);y=a*y+(1-a)*Bs;sy=s@y
    A=H-np.outer(Bs,Bs)/sBs+np.outer(y,y)/sy
    return (A+A.T)/2


def curvature_model(eg,x,H0,seed,g=None,h=.003,max_modes=6,return_samples=False):
    """Symmetric multisecant model from a bounded Krylov subspace.
    Complete basis yields a symmetrized FD Hessian; otherwise no index claim.
    """
    x=np.asarray(x,float);n=len(x);m=min(n,max_modes);U=[];Y=[];rng=np.random.default_rng(2101)
    candidates=[np.asarray(seed,float),np.asarray(g,float) if g is not None else np.zeros(n)]
    for i in range(m):
        z=None
        for cand in candidates+[rng.normal(size=n) for _ in range(3)]+list(np.eye(n)):
            v=cand.copy()
            for _ in range(2):
                for u in U:v-=u*(u@v)
            if np.linalg.norm(v)>1e-9:z=v/np.linalg.norm(v);break
        if z is None:break
        y=(eg(x+h*z)[1]-eg(x-h*z)[1])/(2*h);U.append(z);Y.append(y);candidates=[y, np.asarray(g,float) if g is not None else np.zeros(n)]
    U=np.column_stack(U);Y=np.column_stack(Y);D=Y-H0@U;T=(U.T@D+D.T@U)/2
    H=H0+D@U.T+U@D.T-U@T@U.T;H=(H+H.T)/2
    small=(U.T@Y+Y.T@U)/2;w,V=np.linalg.eigh(small);v=U@V[:,0]
    diag=dict(directions=U.shape[1],dimension=n,step=h,ritz_min=float(w[0]),ritz_residual=float(np.linalg.norm(Y@V[:,0]-w[0]*v)),asymmetry=float(np.linalg.norm(U.T@Y-Y.T@U,2)))
    return (H,v,diag,U,Y) if return_samples else (H,v,diag)


def multisecant_model(H0,samples,x,radius):
    # Keep only local directional data; scale by step length, remove near dependence.
    # The result is a symmetric least-squares interpolation, not exact physical curvature.
    selected=[(u,y) for center,u,y in samples if np.linalg.norm(center-x)<=max(.15,1.5*radius)]
    if not selected:return None,0
    S=np.column_stack([t[0] for t in selected]);Y=np.column_stack([t[1] for t in selected]);U,s,V=np.linalg.svd(S,full_matrices=False);keep=s>max(1e-3*s[0],1e-6);U=U[:,keep];Y=(Y@V[keep].T)/s[keep];D=Y-H0@U;T=(U.T@D+D.T@U)/2;H=H0+D@U.T+U@D.T-U@T@U.T;H=(H+H.T)/2
    if not np.isfinite(H).all() or np.linalg.norm(H,2)>max(100.,30*np.linalg.norm(H0,2)):return None,int(sum(keep))
    return H,int(sum(keep))


def local(eg,x0,kind='minimum',tangent=None,H0=None,gtol=1e-5,maxiter=60,radius=.3,maxdist=4.,h=.003,max_modes=0,on_step=None,surrogate=False,step_limit=None,descriptor=None):
    """Optimize in a fixed chart. No full Hessian during ordinary iterations.
    Minima: damped BFGS trust step. Index-one: reflected mode and residual merit.
    Outside index-one, bounded reflected-work heuristic. Final certification separate.
    """
    x=np.asarray(x0,float).copy();origin=x.copy();n=len(x)
    if n<1:raise ValueError('No active coordinates')
    if kind not in ('minimum','index1'):raise ValueError('Unknown optimizer kind')
    E,g=eg(x);g=np.asarray(g,float);Hbase=np.eye(n)*.25 if H0 is None else np.asarray(H0,float);H=Hbase.copy();v=None;audits=[];hist=[];observations=[(x.copy(),float(E),g.copy())];rejects=0;accepted=0;status='iteration_limit';max_radius=max(radius,1.2);nmodel=0;secants=[];secant_rank=0;active_modes=min(n,max_modes if max_modes else (4 if n>8 else 6));gp_failures=0
    if kind=='index1':
        seed=np.asarray(tangent,float) if tangent is not None else g
        if np.linalg.norm(seed)<1e-12:seed=np.ones(n)
        H,v,diag,U,Y=curvature_model(eg,x,Hbase,seed,g,h,active_modes,True);audits.append(diag);nmodel+=1;secants=[(x.copy(),u,y) for u,y in zip(U.T,Y.T)]
    for it in range(maxiter+1):
        gn=float(np.linalg.norm(g));w,V=np.linalg.eigh(H);idx=int(np.sum(w<-1e-6))
        if gn<=gtol:status='gradient_converged';break
        if it==maxiter:break
        if kind=='minimum':
            p=bounded_step(H,g,radius);pred=-g@p-.5*p@H@p;strategy='damped_bfgs';target_g=g
        else:
            if idx==1:
                v=V[:,0];strategy='residual_newton';A=(V*np.maximum(abs(w),1e-4))@V.T;rhs=g-2*v*(v@g);p=bounded_step(A,rhs,radius);target_g=g;model=g+H@p;pred=.5*(g@g-model@model)
            else:
                j=int(np.argmax(abs(V.T@v)));v=V[:,j];target_g=g-2*v*(v@g);A=(V*np.maximum(abs(w),.04))@V.T;p=bounded_step(A,target_g,radius);pred=-target_g@p;strategy='reflected_mode'
        if step_limit is not None:p=step_limit(p)
        # Optional gradient-enhanced local GP makes microsteps, never certifies a root.
        gp_used=False;gp_diag=None
        if surrogate and gp_failures<2 and kind=='index1' and idx==1 and len(observations)>=3:
            from surrogate_r22 import proposal
            pp,gp_diag=proposal(observations,x,E,g,H,radius,p,descriptor)
            if pp is not None:
                candidate=pp if step_limit is None else step_limit(pp)
                if np.linalg.norm(candidate-pp)<1e-12:p=candidate;gp_used=True
        if kind=='minimum':pred=-g@p-.5*p@H@p
        elif strategy=='residual_newton':
            model=g+H@p;pred=.5*(g@g-model@model)
        else:pred=-target_g@p
        if np.linalg.norm(p)<1e-11 or np.linalg.norm(x+p-origin)>maxdist:status='step_or_domain_limit';break
        en,gg=eg(x+p);gg=np.asarray(gg,float)
        if gp_used:
            predicted=np.asarray(gp_diag['predicted_gradient']);prior_error=np.linalg.norm(g+H@p-gg);actual_error=np.linalg.norm(predicted-gg);gp_diag.update(prospective_gradient_error=float(actual_error),prospective_prior_error=float(prior_error));gp_failures+=int(actual_error>prior_error)
        observations.append(((x+p).copy(),float(en),gg.copy()));observations=observations[-16:]
        if kind=='minimum':actual=E-en
        elif strategy=='residual_newton':actual=.5*(g@g-gg@gg)
        else:actual=-.5*(target_g+gg-2*v*(v@gg))@p
        ratio=float(actual/pred) if pred>1e-30 else -1.;ok=bool(ratio>.08 and (kind=='minimum' or strategy!='reflected_mode' or np.linalg.norm(gg)<=max(4*gn,.1)))
        row=dict(iteration=it+1,accepted=ok,strategy=strategy,E_before=float(E),E_trial=float(en),gradient_before=gn,gradient_trial=float(np.linalg.norm(gg)),step=float(np.linalg.norm(p)),radius=float(radius),ratio=ratio,predicted_reduction=float(pred),actual_reduction=float(actual),model_index=idx,model_min_eigenvalue=float(w[0]),surrogate_used=gp_used,surrogate=gp_diag,multisecant_rank=secant_rank,x_trial=(x+p).tolist())
        hist.append(row)
        if on_step:on_step(row)
        if ok:
            H=damped_bfgs(H,p,gg-g) if kind=='minimum' else bofill(H,p,gg-g)
            if kind=='index1':
                pn=np.linalg.norm(p);secants.append((x+.5*p,p/pn,(gg-g)/pn));secants=secants[-max(12,2*n):];Hm,secant_rank=multisecant_model(Hbase,secants,x+p,radius)
                if Hm is not None and secant_rank>=active_modes:H=Hm
            x=x+p;E,g=en,gg;accepted+=1;rejects=0
            if ratio>.75 and np.linalg.norm(p)>.7*radius:radius=min(max_radius,radius*1.6)
            elif ratio<.25:radius*=.65
        else:
            radius*=.4;rejects+=1
            if kind=='index1' and rejects>=2 and radius>1e-6:
                H,v,diag,U,Y=curvature_model(eg,x,Hbase,v,g,h,active_modes,True);audits.append(diag);nmodel+=1;secants=[(x.copy(),u,y) for u,y in zip(U.T,Y.T)];rejects=0
        if radius<1e-7:status='trust_radius_exhausted';break
    return dict(x=x.tolist(),E=float(E),gradient_norm=float(np.linalg.norm(g)),status=status,history=hist,accepted_steps=accepted,rejected_steps=len(hist)-accepted,curvature_models=nmodel,curvature_audits=audits,model_index_not_certificate=int(np.sum(np.linalg.eigvalsh(H)<-1e-6)),model_hessian=H.tolist(),surrogate_failure_count=gp_failures)



def molecular(o,x,m,kind='minimum',gtol=1e-5,maxiter=60,radius=.3,h=.003,ctol=1e-6,surrogate=False,max_modes=0):
    from vibrations_r22 import classify
    from internals_r22 import metric,PairDescriptor
    x=np.asarray(x,float);m=np.asarray(m,float);origin=x.copy();y=x.copy();report=getattr(o,'report',None);E0,g0=o.eg(x);run_id=report.molecular_start(x,E0,g0,kind) if hasattr(report,'molecular_start') else None
    remaining=maxiter;allrows=[];audits=[];charts=[];previous_H=None;previous_Q=None;total_models=0;accepted=0
    for epoch in range(12):
        Q,V,s=chart(y,m);base=y.copy();unpack=lambda q:base+(Q@q).reshape(base.shape)
        H0,metric_info=metric(base,Q,getattr(o,'els',None));transport=False
        if previous_H is not None and previous_Q.shape[1]==Q.shape[1]:
            T=previous_Q.T@(s[:,None]**2*Q)
            if np.linalg.svd(T,compute_uv=False)[-1]>.85:
                Ht=T.T@previous_H@T;w,U=np.linalg.eigh(Ht);H0=(U*np.clip(w if kind=='minimum' else abs(w),.025,20.))@U.T;transport=True
        charts.append(dict(epoch=epoch,dimension=Q.shape[1],origin_bohr=base.tolist(),metric=metric_info,transported_model=transport))
        if hasattr(o,'event'):o.event('MOLECULAR_CHART',epoch=epoch,dimension=Q.shape[1],metric=metric_info,transported_model=transport)
        def eg(q):
            E,g=o.eg(unpack(q));return E,Q.T@g.ravel()
        def on_step(row):
            row['chart_epoch']=epoch;row['iteration']+=len(allrows)
            if run_id is not None:report.molecular_step(dict(row,cartesian_bohr=unpack(np.asarray(row['x_trial'])).tolist()),kind,run_id)
        def step_limit(p):
            maxatom=np.max(np.linalg.norm((Q@p).reshape(x.shape),axis=1));return p*min(1.,.20/max(maxatom,1e-30))
        r=local(eg,np.zeros(Q.shape[1]),kind,H0=H0,gtol=gtol/(2*np.sqrt(np.max(m))),maxiter=remaining,radius=radius,maxdist=1.2,h=h,max_modes=max_modes,on_step=on_step,surrogate=surrogate and Q.shape[1]<160,step_limit=step_limit,descriptor=PairDescriptor(base,Q) if surrogate and Q.shape[1]<160 else None)
        y=unpack(np.asarray(r['x']));allrows.extend(r['history']);remaining-=len(r['history']);accepted+=r['accepted_steps'];audits.extend(r['curvature_audits']);total_models+=r['curvature_models'];previous_H=np.asarray(r.pop('model_hessian'));previous_Q=Q
        _,g=o.eg(y);moved=np.linalg.norm(s*(y-base).ravel())
        if np.linalg.norm(g)<=gtol or remaining<=0 or moved<.03 or r['status'] not in ('step_or_domain_limit','gradient_converged'):break
    r.update(history=allrows,accepted_steps=accepted,rejected_steps=len(allrows)-accepted,curvature_audits=audits,curvature_models=total_models,charts=charts,cartesian_bohr=y.tolist())
    if run_id is not None:report.molecular_candidate(run_id,y,r)
    c,mode=classify(o,y,m,gtol,h,ctol,expected=kind);r.update(classification=c,success=c['kind']==kind,drift_A=distance(origin,y),coordinate_system='recharted mass-weighted tangent; redundant internal metric',identity_requires_review=distance(origin,y)[1]>.5)
    if run_id is not None:report.molecular_end(run_id,y,r)
    return y,r,mode


def minimize_molecule(o,x,m,gtol=1e-5,maxcycles=8,inner=25,trust=.3):
    y,r,_=molecular(o,x,m,'minimum',gtol,maxiter=maxcycles*2,radius=trust)
    return y,r
