"""Opt-in recovery along nonlinear internal coordinates for torsional stalls."""
import numpy as np
from numpy.linalg import norm
from internal_chart import Internal
from molecular import transport
from optts_metric_r314 import metric,tr,unit,follow,sym,schur,complement,profile
from freq_r314 import chart
from optts_r314 import bofill
from integrated_r314 import Session

def arc(eg,x,m,elements,B,policy,data,*,continuation=True):
    """Generate a candidate only. Local inverse with fixed merit per trial."""
    p=policy;origin=x.copy();scale=np.repeat(np.sqrt(m),3)
    e,G=eg(x);rad=p.radius
    best=(norm(G),x.copy());previous=None;prior=None
    rejected=0;used=False;reason='iteration_limit';chart_count=0
    data.update(seed=x.copy(),B0=B.copy(),history=[],variant='C',best=best)
    for i in range(p.maxiter+1):
        Q=chart(x,m).Q;g=Q.T@G.ravel();n=len(g)
        if norm(G)<=p.gtol and norm(g)<=p.gtol/(2*np.sqrt(max(m))):
            reason='candidate';break
        if i==p.maxiter:break
        phi=Internal(x,Q,elements)
        if len(B)!=n:raise ValueError('lost chart dimension')
        origin_q=np.zeros(n)
        K=phi.connection(origin_q,g)
        H=sym(B-K);w,V=np.linalg.eigh(H)
        if previous is None:
            previous=V[:,0];prior=previous.copy()
        v,md=follow(H,previous,prior)
        W,wd=metric(H,phi.rows)
        row=dict(iteration=i,x_bohr=x,gradient_R=norm(G),gradient_q=g,radius=rad,E=e,
                 eigenvalues=w,mode=md,mode_vector=v,metric=wd,connection_norm=norm(K),
                 accepted=False,chart=chart_count,model_index=int(sum(w< -1e-6)))
        data['history'].append(row)
        def valid(z):
            return (norm(scale*(z-origin).ravel())<=p.maxdist and
                    min(norm(a-b) for j,a in enumerate(z) for b in z[:j])>p.min_pair_bohr)
        via_profile=False
        if continuation and rejected>=2 and not used:
            used=True
            def allowed(t):
                try:
                    q,A,d=phi.invert(t,cap=.095)
                    return valid(phi.cart(q))
                except ValueError:return False
            def ev(t):
                q,A,d=phi.invert(t,cap=.095)
                en,gn=eg(phi.cart(q))
                return en,np.linalg.solve(A.T,Q.T@gn.ravel())
            step,knots,why=profile(ev,origin_q,H,v,span=.08,tol=p.gtol/(8*np.sqrt(max(m))),
                                   cap=.04,domain=allowed)
            row.update(profile=knots,profile_result=why)
            if step is None:reason=why;row['reason']=why;break
            via_profile=True
        else:
            step,info=tr(H,g,W,rad)
            row['TR']=info
            try:
                _,sd=schur(H,g,v)
                row['schur']=sd
            except ValueError as exc:row['schur']=str(exc)
        for _ in range(9):
            try:
                q,A,inverse=phi.invert(step)
                z=phi.cart(q)
                if valid(z):break
            except ValueError:pass
            if via_profile:raise ValueError('invalid continued seed')
            step*=.5
        else:reason='geometry_boundary';row['reason']=reason;break
        t=inverse['realized'];model=g+H@t
        pred=.5*(g@g-model@model)
        row.update(step=t,step_q=q,inverse=inverse,pred=pred,size=norm(q),size_W=np.sqrt(t@W@t))
        if pred<=64*np.finfo(float).eps*max(1.e-16,g@g) and not via_profile:
            reason='null_or_unresolved';row['reason']=reason;break
        en,Gn=eg(z);gn=np.linalg.solve(A.T,Q.T@Gn.ravel())
        act=.5*(g@g-gn@gn)
        rho=act/pred if pred>1e-20 else None
        row.update(trial_energy=en,trial_gradient=norm(gn),trial_gR=norm(Gn),trial_bohr=z,
                   actual=act,rho=rho,y=gn-g,defect_absolute=norm(gn-model),
                   defect=norm(gn-model)/max(norm(gn-g),norm(H@t),1e-14))
        if ((not via_profile and rho is not None and rho>.1)
            or (via_profile and norm(Gn)<norm(G) and act>0)):
            Hp=bofill(H,t,gn-g)
            Bq=sym(A.T@Hp@A+phi.connection(q,gn))
            Qnew=chart(z,m).Q
            B,sv=transport(Bq,Q,Qnew,m)
            T=Q.T@(scale[:,None]**2*Qnew)
            previous=unit(T.T@np.linalg.solve(A,v))
            prior=unit(T.T@prior)
            row.update(accepted=True,overlap_min=sv[-1],secant_residual=norm(Hp@t-(gn-g)),
                       reason='continued' if via_profile else 'accepted')
            x,e,G=z,en,Gn;rejected=0;chart_count+=1
            if norm(G)<best[0]:best=norm(G),x.copy();data['best']=best
            if not via_profile:
                if rho>.75 and row['size_W']>.7*rad:rad=min(1.6*rad,.20)
                elif rho<.25:rad*=.65
        else:
            row['reason']='merit_veto';rad*=.4;rejected+=1
        if rad<1.e-7 or rejected>=5:reason='stalled';break
    data.update(status=reason,x=x,E=e,final_gR=norm(G),final_B=B,charts=chart_count,success=False)
    return data

def curved(s,x,B,elements,data,reserve=92):
    p=s.policy
    if (type(s) is not Session or p.gtol>1.e-5 or p.h!=.003 or p.ctol!=1.e-6 or p.maxdist>4
        or p.min_pair_bohr<.35 or p.rigid_tol>1e-7 or reserve<4*len(B) or s.budget-s.calls<=reserve):
        raise ValueError('unqualified policy or budget')
    stage=s.view(s.budget-s.calls-reserve)
    arc(stage.eg,x,s.m,elements,B,p,data)
    data['search_calls']=s.calls
    if data['status']=='candidate':
        z=data['x'];c=s.certify(z)
        data.update(certificate=c,status=c['kind'])
        if c['kind']=='index1':
            s.verify(z,c)
            data['success']=bool(c['gradient_norm']<=p.gtol and c['index']==1)
    return data
