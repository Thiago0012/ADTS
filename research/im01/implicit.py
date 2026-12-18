"""Experimental implicit BDF2 integrator for normalized steepest descent.
H is only a solver preconditioner. All accepted points use actual PES gradients.
"""
from dataclasses import replace
import numpy as np
from numpy.linalg import norm
from irc_r314 import (MassOracle, launch_curvature, transverse_probe, polyline_distance,
                       BudgetExhausted, GeometryDomainRejected)
from optts_r314 import bofill
from integrated_r314 import Session,distance

def trace(o,x,v,sign,s,H,accel=None):
    if sign not in (-1,1):raise ValueError('invalid branch')
    refreshes=[];path=[];rejections=[];warnings=[];arc=0.;before=o.calls
    # Estimate the separation of stiff and reaction scales at launch.
    # Apply the costlier bordered corrector only to highly anisotropic launches.
    scale_ratio=float(norm(H,2)/max(abs(v@H@v),1.e-30))
    accepted=0;consecutive=0;prior=None;eye=np.eye(len(x))
    def out(reason):
        return dict(status=reason,sign=sign,arc=arc,path=path,accepted=accepted,
                    rejections=rejections,refreshes=refreshes,warnings=warnings,new_calls=o.calls-before,
                    integrator='IM01-BDF2',launch_ratio=scale_ratio,settings=vars(s))
    def field(q):
        E,g=o.eg(q)
        if not np.isfinite(E) or not np.isfinite(g).all():raise ValueError('invalid PES evaluation')
        return E,g,-g/norm(g) if norm(g)>1.e-15 else None
    stat=getattr(o,'stationary_norm',norm)
    def log(stage,step,**kw):
        path.append(dict(q=q.copy(),E=E,gradient_mw=g.copy(),stationarity_norm=stat(g),
                         stage=stage,arc=arc,step=step,**kw))
    try:
        q=x.copy();E,g,d=field(q);E0=E;log('origin',0.)
        h=min(s.kick,.75*s.max_step)
        for _ in range(18):
            q=x+sign*h*v
            if accel is not None:q+=.5*h*h*accel
            E,g,d=field(q)
            if E<E0 and d is not None and d@(sign*v)>0:break
            h*=.5
        else:return out('launch_failed')
        arc=norm(q-x);log('launch',arc)
        h=min(s.max_step,max(h,.02))
        while True:
            if prior is not None and stat(g)<=s.gtol:
                _,sec,_,oldg=prior
                kappa=(sec@(g-oldg))/(sec@sec)
                if kappa>0 and norm(g)<=.00035*kappa:return out('stationary_zone')
            if d is None:return out('undefined_direction')
            if accepted>=s.max_steps:return out('step_limit')
            if arc>=s.max_arc:return out('arc_limit')
            h=min(h,s.max_step,s.max_arc-arc)
            if prior is not None:
                last,p0,d0,g0=prior
                kappa=(p0@(g-g0))/(p0@p0)
                if kappa>0:h=min(h,.60*norm(g)/kappa)
                h=min(h,1.5*last)
            if h<s.min_step:return out('step_floor')
            # A soft valley can rotate by a large angle. Longitudinal
            # secants alone then lose its stiff transverse block. Rebuild
            # the *solver* in the full mass frame after repeated failures.
            if (consecutive>=2 and len(x)<=30 and len(refreshes)<4 and
                    (not refreshes or arc-refreshes[-1]['arc']>.15)):
                from optts_r314 import full_hessian
                fresh,asym=full_hessian(o,q,s.monitor_h)
                refreshes.append(dict(arc=arc,asymmetry=asym,accepted=asym<=1.e-5))
                if asym<=1.e-5:H=fresh
            if prior is None:
                base=.5*h*d;coef=h*.5;p=h*d
            else:
                r=h/last
                base=(r*r/(1+2*r))*p0;coef=h*(1+r)/(1+2*r)
                p=h*(d+.5*r*(d-d0))
            B=H.copy();u=np.zeros_like(p);a=g
            trial=None
            stiff=scale_ratio>1000 and isinstance(o,MassOracle) and coef*norm(H)>40*norm(g)
            for i in range(12 if stiff else 7):
                if norm(p)>1.2*h:break
                en,gn,dn=field(q+p)
                if dn is None:break
                B=bofill(B,p-u,gn-a)
                defect=p-base-coef*dn
                res=norm(defect)
                if res<=min(.15*(s.atol+s.rtol*norm(p)),1.e-4*h):
                    trial=(en,gn,dn,res);break
                if stiff:
                    from stiff import ward,bordered
                    B=ward(B,o.unpack(q+p),o.m,gn)
                    try:dp=bordered(B,p-base,gn,coef)
                    except (ValueError,np.linalg.LinAlgError):break
                    u,a=p,gn
                    p=p-dp
                    continue
                M=eye+(coef/norm(gn))*(eye-np.outer(dn,dn))@B
                if not np.isfinite(M).all() or np.linalg.cond(M)>1e8:break
                u,a=p,gn
                p=p-np.linalg.solve(M,defect)
            ok=False;error=np.inf;ds=norm(p)
            if trial is not None:
                en,gn,dn,res=trial
                trap=norm(p-.5*h*(d+dn))
                turn=norm(dn-d)
                sag=h*turn/8
                error=max(trap,res,h*turn**2/12)
                tol=s.atol+s.rtol*ds
                ok=(en<E and d@dn>0 and ds<=min(s.max_step,s.max_arc-arc)*(1+1e-6)
                    and error<=tol and sag<=min(.0006,.006*s.max_step))
            if not ok:
                consecutive+=1
                rejections.append(dict(arc=arc,h=h,iterations=i+1,reason='solver' if trial is None else 'acceptance',
                    error=None if not np.isfinite(error) else error))
                if consecutive>=s.max_rejections:return out('rejection_limit')
                h*=.5
                continue
            prior=h,p,d,g
            work=abs(en-E+.5*h*(norm(g)+norm(gn)))
            # Reuse transverse secants measured during the implicit solve.
            # B includes rejected Newton predictors but no surrogate E/g.
            H=bofill(B,p,gn-g)
            q,E,g,d=q+p,en,gn,dn
            arc+=ds;accepted+=1;consecutive=0
            log('integrated',ds,bordered=stiff,parameter_step=h,solver_residual=res,trapezoid_defect=trap,
                energy_work_defect=work,iterations=i+1,sagitta=sag,local_indicator=error,tolerance=tol)
            if s.monitor_every and accepted%s.monitor_every==0:
                b=transverse_probe(o,q,d,s,H);b.update(q=q.copy(),arc=arc);warnings.append(b)
            h*=np.clip(.82*(tol/max(error,1.e-30))**(1/3),.5,1.5)
    except BudgetExhausted:return out('budget_exhausted')
    except GeometryDomainRejected:return out('geometry_domain_rejected')

def connect(s,x):
    if type(s) is not Session:raise TypeError('native session required')
    p=s.policy
    if (p.gtol>1e-5 or p.ctol!=1e-6 or p.h!=.003 or p.path_tol>.005 or
        p.energy_tol>1e-6 or p.identity_tol>.002 or p.rigid_tol>1e-7):
        raise ValueError('unqualified tolerances')
    quota=s.view(p.irc_budget);start=s.calls
    result=dict(status='incomplete',edges=[],branches=[],origin_bohr=x,masses_amu=s.m,protocol=s.pid)
    branches=result['branches']
    try:
        c=s.certify(x,quota);result['saddle_certificate']=c
        if c.get('kind')!='index1':
            result['status']='seed_not_index1';return result
        s.verify(x,c)
        if position_error(c)>.00025:
            result['status']='launch_position_unresolved';return result
        o=MassOracle(quota,x,s.m,p.rigid_tol)
        H=c['projected_hessian'];U=s.s[:,None]*c['chart_Q']
        w,V=np.linalg.eigh(H);v=U@V[:,0];v/=norm(v)
        Hmw=U@H@U.T;cfg=p.irc()
        class Reduced:
            @staticmethod
            def eg(z):
                E,g=o.eg(U@z);return E,U.T@g
        def launch(h):
            a,diag=launch_curvature(Reduced(),np.zeros(U.shape[1]),H,U.T@v,h)
            return U@a,diag
        a,da=launch(cfg.launch_fd);b,db=launch(cfg.launch_fd/np.sqrt(2.))
        use=norm(a-b)<=max(.01*norm(b),1e-5) and .5*cfg.kick*norm(b)<=.25
        result['launch']=dict(first=da,second=db,used=bool(use),difference=norm(a-b))
        for sign in (-1,1):
            for level in (0,1):
                st=replace(cfg,max_step=cfg.max_step/2**level,kick=cfg.kick/2**level,
                    atol=cfg.atol/4**level,rtol=cfg.rtol/2**level,monitor_every=cfg.monitor_every if not level else 0)
                z=trace(o,np.zeros_like(v),v,sign,st,Hmw,b if use else None)
                branches.append(z);z['level']=level
                for f in z['path']:f['cartesian_bohr']=o.unpack(f['q'])
                if z['status']!='stationary_zone':
                    result['status']=z['status'];return result
                y=z['path'][-1]['cartesian_bohr']
                # Separate linear-rank confirmation. The last IRC sample
                # stays unchanged and all of its PES data remain available.
                z['terminal_offset']=0.
                y,off=linear_candidate(y,s.m)
                if 1.e-10<off<=p.identity_tol:
                    z['terminal_offset']=off
                else:
                    y=z['path'][-1]['cartesian_bohr']
                end=s.certify(y,quota);z['endpoint']=end
                if (abs(end['E']-z['path'][-1]['E'])>p.energy_tol or
                        (z['terminal_offset'] and end.get('dimension')!=3*len(y)-5)):
                    result['status']='endpoint_rank_unresolved';return result
                if end.get('kind')!='minimum' or end['E']>=c['E']:
                    result['status']='endpoint_unconfirmed';return result
                s.verify(y,end)
                if position_error(end)>.0005:
                    result['status']='endpoint_position_unresolved';return result
        errors=[];ends=[];energies=[]
        for i in (0,2):
            l,r=branches[i:i+2]
            errors.append(polyline_distance([f['q'] for f in l['path']],[f['q'] for f in r['path']]))
            el,er=l['endpoint'],r['endpoint']
            ends.append(distance(el['geometry_bohr'],er['geometry_bohr'],s.m))
            energies.append(abs(el['E']-er['E']))
        if any(branches[i]['endpoint']['dimension']!=branches[i+1]['endpoint']['dimension'] for i in (0,2)):
            result['status']='endpoint_rank_disagreement';return result
        endpoints=[branches[i]['endpoint']['geometry_bohr'] for i in (1,3)]
        delta=distance(*endpoints,s.m)
        result.update(path_errors=errors,endpoint_errors=ends,energy_errors=energies,distinct_distance=delta)
        passed=bool(np.isfinite([*errors,*ends,*energies,delta]).all() and max(errors)<=p.path_tol and
                    max(ends)<=p.identity_tol and max(energies)<=p.energy_tol and delta>p.identity_tol)
        result['status']='empirical_irc_agreement' if passed else 'path_or_endpoint_disagreement'
        if passed:result['edges']=[dict(minimum_minus=endpoints[0],saddle=x,minimum_plus=endpoints[1])]
        return result
    except (BudgetExhausted,GeometryDomainRejected) as e:
        result['status']=type(e).__name__;return result
    finally:result['logical']=s.calls-start

def newton_shift(c):
    Q=np.asarray(c['chart_Q'])
    g=Q.T@np.asarray(c['samples'][0]['g']).ravel()
    return -np.linalg.solve(c['projected_hessian'],g)

def position_error(c):
    """First-order displacement estimate only, never a bound."""
    return float(norm(newton_shift(c)))

def center(s,x):
    """Retest residual in curvature units before launching an IRC."""
    x=np.asarray(x,float)
    hist=[]
    for i in range(5):
        c=s.certify(x)
        if c.get('kind')!='index1':return dict(status='not_index1',x=x,certificate=c,polish=hist)
        s.verify(x,c)
        dq=newton_shift(c)
        row=dict(key=s.native.key(x),gR=c['gradient_norm'],shift=norm(dq),E=c['E'],cm=c['frequencies_cm1'][0])
        hist.append(row)
        if norm(dq)<=.00025:return dict(status='index1',x=x,certificate=c,polish=hist)
        if norm(dq)>.1 or i==4:break
        step=(c['chart_Q']@dq).reshape(x.shape)
        for k in range(6):
            y=x+step*2.**(-k)
            e,g=s.eg(y)
            if norm(g)<.8*c['gradient_norm']:break
        else:
            # Curved torsional valley: avoid the stiff bond stretch produced
            # by a straight displacement along a soft eigenvector.
            from internal_chart import Internal
            try:
                Q=c['chart_Q'];chart=Internal(x,Q,s.native.els)
                gq=Q.T@np.asarray(c['samples'][0]['g']).ravel()
                H=c['projected_hessian']-chart.connection(np.zeros(len(gq)),gq)
                if np.count_nonzero(np.linalg.eigvalsh(H)<0)!=1:break
                eta=-np.linalg.solve(H,gq)
                if norm(eta)>.1 or eta@dq<=0:break
                steps=[chart.cart(chart.invert(eta*2.**(-j))[0]) for j in range(6)]
            except (ValueError,np.linalg.LinAlgError):
                break
            row['fallback']='internal'
            lam,V=np.linalg.eigh(H)
            W=V[:,lam>max(4*abs(lam[0]),.01)]
            for k,y in enumerate(steps):
                e,g=s.eg(y)
                # Hold the soft amplitude fixed in eta. The gradient is a
                # covector, hence use J^-T. No displacement is accepted on
                # the basis of this model or the sign of the energy alone.
                target=eta*2.**(-k)
                for j in range(3):
                    if norm(g)<.8*c['gradient_norm'] or not W.size:break
                    try:
                        _,J,_=chart.invert(target)
                        grad=np.linalg.solve(J.T,Q.T@g.ravel())
                        delta=-W@np.linalg.solve(W.T@H@W,W.T@grad)
                        trial=target+delta
                        if norm(trial)>.1 or norm(delta)>.25*norm(target):break
                        q,_,_=chart.invert(trial)
                    except (ValueError,np.linalg.LinAlgError):break
                    z=chart.cart(q);ez,gz=s.eg(z)
                    row.setdefault('transverse',[]).append(dict(key=s.native.key(z),
                        gR=norm(gz),size=norm(delta),backtrack=k))
                    if norm(gz)>=norm(g):break
                    y,e,g,target=z,ez,gz,trial
                if norm(g)<.8*c['gradient_norm']:break
            else:break
        row['backtracks']=k
        x=y
    return dict(status='launch_position_unresolved',x=x,certificate=c,polish=hist)


def linear_candidate(x,m):
    origin=np.average(x,axis=0,weights=m)
    z=x-origin
    axis=np.linalg.svd(z*np.sqrt(m[:,None]),full_matrices=False)[2][0]
    y=origin+(z@axis)[:,None]*axis
    return y,float(norm((x-y)*np.sqrt(m[:,None])))
