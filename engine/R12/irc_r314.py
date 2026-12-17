"""R31.4 IRC Q02: adaptive mass-weighted steepest descent, empirical evidence.
q is Euclidean mass-weighted coordinate (bohr sqrt(u)); E in Eh.
No surrogate energy acceptance, no global path error bound or dynamics claim.
"""
from dataclasses import dataclass, replace
import numpy as np
from optts_r314 import Oracle, BudgetExhausted, GeometryDomainRejected, fixed_certificate, bofill, GuardedOracle
from freq_r314 import chart, empirical_from_oracle
from hess_r314 import hvp


def norm(v): return float(np.linalg.norm(v))
def statnorm(o,g):return o.stationary_norm(g) if hasattr(o,'stationary_norm') else norm(g)
def unit(v):
    a=norm(v)
    if a<=1e-15: raise ValueError('zero direction')
    return np.asarray(v,float)/a

@dataclass(frozen=True)
class Settings:
    max_step: float=.12
    min_step: float=1e-9
    atol: float=2e-6  # local coordinate indicator, not global error
    rtol: float=2e-3  # local displacement-relative indicator
    kick: float=.015
    launch_fd: float=.003
    gtol: float=1e-6
    ctol: float=1e-6
    cert_h: float=.003
    max_steps: int=4000
    max_rejections: int=40
    max_arc: float=20.
    integrator: str='hybrid'
    curved_launch: bool=True
    monitor_every: int=0
    monitor_h: float=.003
    monitor_modes: int=2
    def __post_init__(self):
        vals=[self.max_step,self.min_step,self.atol,self.rtol,self.kick,self.launch_fd,self.gtol,self.ctol,self.cert_h,self.max_arc,self.monitor_h]
        if not np.isfinite(vals).all() or min(vals)<=0 or self.min_step>=self.max_step or self.max_steps<1 or self.max_rejections<1 or self.monitor_every<0 or self.monitor_modes<1 or self.integrator not in ('pc2','rk23','ab2_control','exp_pc','hybrid','trap_exp'):
            raise ValueError('invalid IRC controls')


def launch_curvature(o,x,H,v,h):
    """a=q''(0) for normalized IRC: (H_perp-2 lambda I)a=-P T[v,v].
    H and v from independent stationary-point classification. T via central
    second difference of gradients. Direction is computed without third-order tensor.
    Returns empirical diagnostics, not a rigorous launch bound.
    """
    x=np.asarray(x,float);H=np.asarray(H,float);v=unit(v)
    w,U=np.linalg.eigh(H);lam=float(v@H@v)
    if len(w)!=len(x) or lam>=0 or np.sum(w<0)!=1 or norm(H@v-lam*v)>1e-6*max(1,norm(H@v)):
        raise ValueError('requires an index-one Hessian and its negative mode')
    _,g=o.eg(x);_,gp=o.eg(x+h*v);_,gm=o.eg(x-h*v)
    T=(gp+gm-2*g)/(h*h);W=U[:,1:];a=-W@((W.T@T)/(w[1:]-2*lam))
    return a,dict(lambda_negative=lam,curvature_norm=norm(a),residual=norm(W.T@((H-2*lam*np.eye(len(x)))@a+T)),fd_step=h)


def transverse_probe(o,x,d,settings,prior=None):
    """Directional transverse instability warning, not proof of positive complement.
    For small dimension span complete tangent complement; otherwise choose up to k
    orthogonal low-curvature directions of a supplied prior (or deterministic basis).
    """
    basis=o.transverse_basis(x,d) if hasattr(o,'transverse_basis') else None
    if basis is None:
        _,_,Vt=np.linalg.svd(d.reshape(1,-1),full_matrices=True);W=Vt[1:].T
    else:W=basis
    if not W.shape[1]:return dict(status='no_transverse_dimension',sampled=0)
    if prior is not None:
        _,V=np.linalg.eigh(W.T@prior@W);W=W@V
    U=W[:,:settings.monitor_modes];Y=np.column_stack([hvp(o.eg,x,u,settings.monitor_h) for u in U.T]);B=U.T@Y;B=(B+B.T)/2
    # second stencil for lowest Ritz direction; empirical consistency only
    w,V=np.linalg.eigh(B);v=U@V[:,0];z=hvp(o.eg,x,v,settings.monitor_h/np.sqrt(2.));second=float(v@z);delta=abs(second-w[0]);warning=bool(max(second,w[0])+max(settings.ctol,2*delta)<0)
    return dict(status='sampled_transverse_negative' if warning else 'no_negative_detected',sampled=U.shape[1],dimension=W.shape[1],ritz_min=float(w[0]),second=second,disagreement=delta,mode=v,warning=warning)


def trace(o,x,v,sign,settings=Settings(),*,accel=None,guard=None,prior=None):
    """Follow one branch from a previously classified saddle. Public low-level
    routine does not classify x. A branch is never itself a chemical certificate.
    PC2: variable-step AB2 prediction then explicit trapezoidal correction, with
    E/g at corrected point, and predictor/corrector/defect controls.
    RK23: Bogacki-Shampine 3(2), endpoint derivative reused (FSAL).
    ab2_control: AB2 control inspired by R22, with common termination; not exact replay.
    """
    x=np.asarray(x,float);v=unit(v);s=settings;before=o.calls;path=[];warnings=[];rejections=[];status='step_limit';arc=0.;accepted=0;prev=None;last_h=None
    if sign not in (-1,1):raise ValueError('branch sign')
    def eg(q):
        if guard is not None and not guard(q):raise GeometryDomainRejected('IRC domain')
        return o.eg(q)
    def field(q):
        E,g=eg(q);ng=norm(g);return E,g,-g/ng if ng>1e-15 else None
    def row(q,E,g,ds,**kw):return dict(q=q.copy(),E=float(E),gradient_mw=g.copy(),gradient_norm=norm(g),stationarity_norm=statnorm(o,g),arc=float(arc),step=float(ds),**kw)
    Hmodel=None if prior is None else np.asarray(prior,float).copy();time_cap=None
    method=s.integrator;switches=[]
    if Hmodel is not None and (Hmodel.shape!=(x.size,x.size) or not np.isfinite(Hmodel).all()):raise ValueError('invalid Hessian prior')
    if method in ('exp_pc','hybrid','trap_exp') and Hmodel is None:raise ValueError('curvature integrator requires initial Hessian model')
    if method=='hybrid':
        method='exp_pc' if accel is not None and norm(accel)*s.max_step>.03 else 'pc2'
        switches.append(dict(arc=0.,method=method,reason='launch curvature heuristic'))
    try:
        E0,g0=eg(x);path.append(row(x,E0,g0,0.,stage='saddle'))
        if statnorm(o,g0)>s.gtol: return dict(status='nonstationary_seed',path=path,new_calls=o.calls-before,sign=sign)
        kick=min(s.kick,s.max_step*.75);a=np.zeros_like(x) if accel is None else np.asarray(accel,float)
        for _ in range(18):
            q=x+sign*kick*v+.5*kick*kick*a;E,g,d=field(q)
            if E<E0 and d is not None and d@(sign*v)>0:break
            kick*=.5
        else: return dict(status='launch_failed',path=path,new_calls=o.calls-before,sign=sign)
        arc=norm(q-x);path.append(row(q,E,g,arc,stage='launch'));h=min(s.max_step,max(kick,.02));consecutive=0
        for _ in range(s.max_steps+s.max_steps*s.max_rejections):
            ng=norm(g)
            if statnorm(o,g)<=s.gtol:status='stationary_zone';break
            if accepted>=s.max_steps:break
            if arc>=s.max_arc:status='arc_limit';break
            if d is None:status='undefined_direction';break
            h=min(h,s.max_step,s.max_arc-arc)
            # Positive directional curvature estimates distance to stationary point.
            # A heuristic step cap, not a proof of endpoint identity.
            if s.integrator=='hybrid' and method=='pc2' and accepted>=5 and (consecutive>=3 or h<.12*s.max_step) and prev is not None and abs(float(d@prev[0]))<.999999:
                method='exp_pc';time_cap=None;switches.append(dict(arc=arc,method=method,reason='small normalized steps or repeated rejects'));h=min(s.max_step,max(h,.025))
            if prev is not None and method in ('pc2','rk23','trap_exp'):
                old_g,old_q=prev[1:];p=q-old_q;kap=float(p@(g-old_g)/(p@p)) if p@p>0 else 0.
                if method=='trap_exp' and kap>0 and ng/kap<.025:
                    method='exp_pc';time_cap=None;prev=None
                    switches.append(dict(arc=arc,method=method,reason='positive secant, estimated tail below .025',distance=ng/kap))
                elif kap>0:h=min(h,max(s.min_step,.75*ng/kap))
            if h<s.min_step:status='step_floor';break
            midrow=None;dt=None
            if method=='trap_exp':
                # Normalized flow: solve p=h(d0+d1)/2. The model affects
                # Newton corrections only, never the accepted vector field.
                I=np.eye(len(q))
                chord=h*d
                if prev is not None:
                    chord+=.5*h*h/last_h*(d-prev[0])
                elif accel is not None:
                    chord+=.5*h*h*accel
                for correction in range(4):
                    y=q+chord;en,gn,dn=field(y)
                    if dn is None:break
                    residual=chord-.5*h*(d+dn)
                    if norm(residual)<=s.atol+s.rtol*norm(chord) or correction==3:break
                    J=I+(.5*h/norm(gn))*(I-np.outer(dn,dn))@Hmodel
                    if np.linalg.cond(J)>1e6:break
                    update=np.linalg.solve(J,residual)
                    if norm(update)>.5*h:break
                    chord-=update
                if dn is None:
                    err=h
                else:
                    turn=norm(dn-d)
                    # Tangent error indicator for a circular arc; sagitta
                    # controlled independently of the algebraic residual.
                    err=max(norm(residual),h*turn**2/12)
                    if h*turn/8>min(.0006,.006*s.max_step):err=max(err,h)
                order=3
            elif method=='exp_pc':
                w,V=np.linalg.eigh((Hmodel+Hmodel.T)/2);z=V.T@g
                # Integrate dq/dt=-g(q), whose oriented curves equal normalized IRC.
                # Local model g(q+p)=g+Hp. Cap negative exponent to avoid overflow.
                tmax=min(1000.,1./max(1e-12,-float(w[0])))
                if time_cap is not None:tmax=min(tmax,time_cap)
                def factors(t):
                    return np.divide(-np.expm1(-t*w),w,out=np.full_like(w,t),where=abs(w)>1e-12)
                def advance(gg,t):return -V@(factors(t)*(V.T@gg))
                dt=tmax
                if norm(advance(g,dt))>h:
                    lo,hi=0.,dt
                    for _ in range(45):
                        t=(lo+hi)/2
                        if norm(advance(g,t))>h:hi=t
                        else:lo=t
                    dt=lo
                if dt<=1e-15:status='time_step_floor';break
                mid=q+advance(g,dt/2);em,gm,dm=field(mid)
                y=mid+advance(gm,dt/2);en,gn,dn=field(y)
                full=q+advance(g,dt);g_pred=np.exp(-w*dt/2)*(V.T@gm)
                err=max(norm(y-full),norm(V@(factors(dt/2)*(V.T@gn-g_pred))))
                # Keep the sampled curve resolved even on an exactly quadratic PES.
                chord=y-q;length=norm(chord);frac=np.clip((mid-q)@chord/max(length*length,1e-30),0,1)
                sag=norm(mid-q-frac*chord)
                err=max(err,sag);order=2
                midrow=(mid,em,gm,dm,sag);h_actual=norm(mid-q)+norm(y-mid)
            elif method=='rk23':
                _,_,k2=field(q+.5*h*d)
                if k2 is None:k2=d
                _,_,k3=field(q+.75*h*k2)
                if k3 is None:k3=k2
                y=q+h*(2*d/9+k2/3+4*k3/9);en,gn,dn=field(y)
                k4=d if dn is None else dn
                low=q+h*(7*d/24+k2/4+k3/3+k4/8);err=norm(y-low)
                order=3
            elif method=='pc2':
                dp=d if prev is None else d+(h/(2*last_h))*(d-prev[0]);pred=q+h*dp
                _,_,kp=field(pred);kp=d if kp is None else kp
                y=q+.5*h*(d+kp);en,gn,dn=field(y)
                err=max(norm(y-pred),norm(y-q-.5*h*(d+(d if dn is None else dn))))
                order=2 if prev is None else 3
            else:
                p=h*d if prev is None else h*(d+(h/(2*last_h))*(d-prev[0]));y=q+p;en,gn,dn=field(y)
                err=norm(p-.5*h*(d+(d if dn is None else dn)));order=2
            ds=norm(y-q) if midrow is None else h_actual;tol=max(1e-7,s.rtol*ds) if method=='ab2_control' else s.atol+s.rtol*ds
            angle=float(d@dn) if dn is not None else 0.
            # Energy identity dE/ds=-||g||; trapezoidal residual is diagnostic only.
            work_defect=abs((en-E)+.5*h*(ng+norm(gn)))
            ok=bool(en<E and ds<=min(s.max_step,s.max_arc-arc)*1.000001 and (angle>0 or statnorm(o,gn)<=s.gtol) and err<=tol)
            if midrow is not None:ok=bool(ok and E>midrow[1]>en and midrow[3] is not None and d@midrow[3]>0 and (dn is not None and midrow[3]@dn>0 or statnorm(o,gn)<=s.gtol))
            if not ok:
                rejections.append(dict(arc=arc,h=h,trial=y.copy(),method=method,local_indicator=err,tolerance=tol,energy_delta=float(en-E),direction_cosine=angle));consecutive+=1
                if consecutive>=s.max_rejections:status='rejection_limit';break
                factor=max(.15,min(.5,.8*(tol/max(err,1e-30))**(1/order)))
                if dt is not None:time_cap=dt*factor
                h*=factor
                if h<s.min_step:status='step_floor';break
                continue
            prev=(d.copy(),g.copy(),q.copy());last_h=h
            if midrow is not None:
                mid,em,gm,dm,sag=midrow;d1=norm(mid-q);d2=norm(y-mid)
                Hmodel=bofill(Hmodel,mid-q,gm-g);Hmodel=bofill(Hmodel,y-mid,gn-gm)
                arc+=d1;path.append(row(mid,em,gm,d1,stage='integrated_midpoint',flow_time=dt/2,method=method))
                q,E,g,d=y,en,gn,dn;arc+=d2;accepted+=1;consecutive=0
                path.append(row(q,E,g,d2,stage='integrated',flow_time=dt/2,method=method,local_indicator=err,tolerance=tol,midpoint_sagitta=sag,direction_cosine=angle))
                time_cap=dt*np.clip(.85*(tol/max(err,1e-30))**.5,.5,2.)
            else:
                if Hmodel is not None and s.integrator in ('hybrid','trap_exp'):Hmodel=bofill(Hmodel,y-q,gn-g)
                q,E,g,d=y,en,gn,dn;arc+=ds;accepted+=1;consecutive=0
                path.append(row(q,E,g,ds,stage='integrated',parameter_step=h,method=method,local_indicator=err,tolerance=tol,energy_work_defect=work_defect,direction_cosine=angle,
                    corrections=correction if method=='trap_exp' else None))
            if s.monitor_every and accepted%s.monitor_every==0 and d is not None:
                probe_oracle=GuardedOracle(o,guard) if guard is not None and not hasattr(o,'transverse_basis') else o;p=transverse_probe(probe_oracle,q,d,s,Hmodel if Hmodel is not None else prior);p.update(q=q.copy(),arc=arc);warnings.append(p)
            h=min(s.max_step,h*np.clip(.85*(tol/max(err,1e-30))**(1/order),.5,1.6))
    except BudgetExhausted:status='budget_exhausted'
    except GeometryDomainRejected:status='geometry_domain_rejected'
    return dict(status=status,sign=sign,path=path,warnings=warnings,rejections=rejections,accepted=accepted,new_calls=o.calls-before,arc=arc,integrator=s.integrator,settings=vars(s),switches=switches)


def polyline_distance(A,B):
    """Symmetric maximum sampled vertex-to-segment distance, not Hausdorff bound."""
    A=np.asarray(A,float);B=np.asarray(B,float)
    def one(P,Q):
        d=np.diff(Q,axis=0);den=np.maximum(np.einsum('ij,ij->i',d,d),1e-30);out=0.
        for p in P:
            t=np.clip(np.einsum('ij,ij->i',p-Q[:-1],d)/den,0,1);out=max(out,float(np.min(np.linalg.norm(p-Q[:-1]-t[:,None]*d,axis=1))))
        return out
    if len(A)<2 or len(B)<2:return float('inf')
    return max(one(A,B),one(B,A))


def connect(o,x,settings=Settings(),**kwargs):
    """Public fixed-chart path always performs its own independent tests."""
    forbidden={'certificate','launch_H','launch_v','endpoint_classifier','endpoint_distance','acceleration'}
    if forbidden.intersection(kwargs):raise ValueError('external launch or classification forbidden')
    return _connect(o,x,settings,**kwargs)


def _connect(o,x,settings=Settings(),*,path_tol=.005,endpoint_tol=.002,energy_tol=1e-6,guard=None,certificate=None,launch_H=None,launch_v=None,endpoint_classifier=None,endpoint_distance=None):
    """Two signs, two resolutions, independently classify endpoints. Fixed chart
    default, or molecular adapter with independently computed FREQ certificates.
    No positive evidence from merely matching endpoints or a preliminary path.
    """
    if guard is not None and endpoint_classifier is None:o=GuardedOracle(o,guard)
    before=o.calls;x=np.asarray(x,float);s=settings;result=dict(status='inconclusive',branches=[],edges=[],scope='empirical numerical IRC agreement; not rigorous global bound')
    try:
        count=o.calls;c=fixed_certificate(o,x,gtol=s.gtol,ctol=s.ctol,h=s.cert_h) if certificate is None else certificate
        result['saddle_certificate']=c;result['saddle_new_calls']=o.calls-count
        E0,g0=o.eg(x)
        if c.get('kind')!='index1' or statnorm(o,g0)>s.gtol or abs(c['E']-E0)>1e-10:result['status']='seed_not_index1';return result
        H=np.asarray(c['projected_hessian'] if launch_H is None else launch_H);v=unit(c['unstable_mode'] if launch_v is None else launch_v)
        # for molecular adapter launch H lifted to full mass-weighted space, zeros
        # removed by using launch_curvature in its fixed internal subspace instead.
        accel=None
        count=o.calls
        if s.curved_launch:
            if isinstance(o,MassOracle):
                # Project T[v,v] at the origin, never integrate in this chart.
                U=o.s[:,None]*c['chart_Q']
                class Internal:
                    def eg(self,q):
                        e,g=o.eg(U@q)
                        return e,U.T@g
                def estimate(h):
                    a,diag=launch_curvature(Internal(),np.zeros(U.shape[1]),c['projected_hessian'],U.T@v,h)
                    return U@a,diag
            else:
                def estimate(h):return launch_curvature(o,x,H,v,h)
            a,diag=estimate(s.launch_fd);b,diag2=estimate(s.launch_fd/np.sqrt(2.));diff=norm(a-b)
            use=diff<=max(.01*norm(b),1e-5) and .5*s.kick*norm(b)<=.25
            accel=b if use else None
            result['launch']=dict(diag,second=diag2,disagreement=diff,used=bool(use),acceleration=accel)
        result['launch_new_calls']=o.calls-count
        for sign in (-1,1):
            for level in (0,1):
                cfg=replace(s,max_step=s.max_step/2**level,kick=s.kick/2**level,atol=s.atol/4**level,rtol=s.rtol/2**level,monitor_every=s.monitor_every if level==0 else 0)
                t=trace(o,x,v,sign,cfg,accel=accel,guard=guard,prior=H);t['level']=level
                result['branches'].append(t)
                if t['status']=='budget_exhausted':
                    result['status']='budget_exhausted';return result
                if t['status']=='stationary_zone':
                    q=t['path'][-1]['q'];count=o.calls;t['endpoint']=fixed_certificate(o,q,gtol=s.gtol,ctol=s.ctol,h=s.cert_h) if endpoint_classifier is None else endpoint_classifier(q);t['endpoint_new_calls']=o.calls-count
        br=result['branches'];good=all(b.get('endpoint',{}).get('kind')=='minimum' for b in br)
        if not good:result['status']='endpoint_unconfirmed';return result
        dist=endpoint_distance or (lambda a,b:norm(a-b));errors=[];ends=[]
        for i in (0,2):
            a,b=br[i:i+2];P=[p['q'] for p in a['path']];Q=[p['q'] for p in b['path']]
            errors.append(polyline_distance(P,Q));ends.append(dist(P[-1],Q[-1]))
        distinct=dist(br[1]['path'][-1]['q'],br[3]['path'][-1]['q'])>endpoint_tol
        energy_match=all(abs(br[i]['endpoint']['E']-br[i+1]['endpoint']['E'])<=energy_tol for i in (0,2))
        same_path=all(np.isfinite(errors)) and max(errors)<=path_tol and max(ends)<=endpoint_tol and energy_match
        result.update(path_errors=errors,endpoint_errors=ends,distinct_endpoints=bool(distinct),energy_match=bool(energy_match))
        if same_path and distinct:
            result['status']='empirical_irc_agreement';result['edges']=[dict(kind='numerically_supported_min_ts_min',minimum_minus=br[1]['path'][-1]['q'],saddle=x,minimum_plus=br[3]['path'][-1]['q'])]
        else:result['status']='path_or_endpoint_disagreement'
    except BudgetExhausted:result['status']='budget_exhausted'
    except GeometryDomainRejected:result['status']='geometry_domain_rejected'
    finally:result['new_calls']=o.calls-before
    return result


class MassOracle:
    """Full Cartesian mass-weighted coordinates, no moving chart derivative.
    Test rigid gradient consistency rather than silently projecting it out.
    """
    def __init__(self,parent,x,masses,rigid_tol=1e-7):
        self.parent=parent;self.x=np.asarray(x,float);self.m=np.asarray(masses,float);self.s=np.repeat(np.sqrt(self.m),3);self.rigid_tol=rigid_tol
        chart(self.x,self.m)
    def stationary_norm(self,g):return norm(np.asarray(g)*self.s)
    def transverse_basis(self,q,d):
        ch=chart(self.unpack(q),self.m);U=ch.internal;v=U.T@d
        if norm(v)<1e-12:raise GeometryDomainRejected('undefined internal path tangent')
        _,_,Vt=np.linalg.svd(v.reshape(1,-1),full_matrices=True);return U@Vt[1:].T
    @property
    def calls(self):return self.parent.calls
    def unpack(self,q):return self.x+(np.asarray(q)/self.s).reshape(self.x.shape)
    def eg(self,q):
        x=self.unpack(q)
        if min(norm(x[i]-x[j]) for i in range(len(x)) for j in range(i))<=.15:raise GeometryDomainRejected('coincident or too-close nuclei')
        ch=chart(x,self.m)
        if ch.geometry_status=='near_linear_ambiguous':raise GeometryDomainRejected('ambiguous rotation rank')
        E,g=self.parent.eg(x);gm=g.ravel()/self.s
        if norm(ch.rigid.T@gm)>self.rigid_tol:raise GeometryDomainRejected('non-invariant rigid gradient')
        return E,gm


def connect_molecular(parent,x,masses,settings=Settings(),**kwargs):
    """Native adapter: independent FREQ at TS and endpoints, full MW descent.
    Linear/near-linear changes not hidden by a fixed reduced chart. Current
    adapter checks launch curvature only for the experimental trap_exp policy.
    """
    if set(kwargs)-{'path_tol','endpoint_tol','energy_tol'}:
        raise ValueError('unsupported molecular path override')
    s=replace(settings,curved_launch=settings.curved_launch and settings.integrator=='trap_exp');o=MassOracle(parent,x,masses);z=np.zeros(o.x.size);start=o.calls
    def classify(z):
        if hasattr(parent,'classify'):
            from integrated_r314 import Quota
            if type(parent) is not Quota:raise ValueError('external molecular classification forbidden')
            c=parent.classify(z,masses,s.gtol,s.ctol,s.cert_h)
        else:
            c=empirical_from_oracle(parent,z,masses,gtol=s.gtol,ctol=s.ctol,h=s.cert_h)
        from freq_r314 import spectrum_ok
        if c['kind']!='unconfirmed' and not spectrum_ok(c):raise ValueError('invalid spectrum')
        return c
    try:c=classify(x)
    except BudgetExhausted:return dict(status='budget_exhausted',edges=[],branches=[],total_new_calls=o.calls-start)
    before=o.calls
    if c.get('kind')!='index1':return dict(status='seed_not_index1',saddle_certificate=c,edges=[],branches=[],total_new_calls=o.calls-start)
    H=c['projected_hessian'];w,V=np.linalg.eigh(H);Q=c['chart_Q'];U=o.s[:,None]*Q;v=U@V[:,0];Hmw=U@H@U.T
    def ep(q):return classify(o.unpack(q))
    def guard(q):
        xx=o.unpack(q);return min(norm(xx[i]-xx[j]) for i in range(len(xx)) for j in range(i))>.15
    def aligned_distance(a,b):
        A=o.unpack(a);B=o.unpack(b);A=A-np.average(A,axis=0,weights=o.m);B=B-np.average(B,axis=0,weights=o.m)
        U,_,Vt=np.linalg.svd((B*o.m[:,None]).T@A);R=U@np.diag([1,1,np.linalg.det(U@Vt)])@Vt
        return norm((A-B@R)*np.sqrt(o.m)[:,None])
    r=_connect(o,z,s,certificate=c,launch_H=Hmw,launch_v=v,endpoint_classifier=ep,guard=guard,endpoint_distance=aligned_distance,**kwargs)
    r['saddle_new_calls']=before-start
    r['coordinate_system']='full mass-weighted Cartesian displacement from TS';r['origin_bohr']=o.x;r['masses_amu']=o.m
    r['total_new_calls_from_after_saddle_freq']=o.calls-before;r['total_new_calls']=o.calls-start;r['molecular_curved_launch_enabled']=r.get('launch',{}).get('used',False)
    for b in r['branches']:
        for p in b['path']:
            p['cartesian_bohr']=o.unpack(p['q'])
            native=getattr(getattr(parent,'parent',parent),'native',None)
            if hasattr(native,'key'):p['evaluation_id']=native.key(p['cartesian_bohr'])
    return r


def reaction_network(o,seeds,settings=Settings(),**kwargs):
    """Integrate existing OPTTS stationary candidates, keep every failure.
    Fixed-chart identity: no permutation or molecular isomer equivalence claim.
    Distinct TS may connect the same endpoint pair; no global coverage claim.
    """
    start=o.calls;nodes=[];edges=[];runs=[];tol=kwargs.get('endpoint_tol',.002);etol=kwargs.get('energy_tol',1e-6)
    def add(q,E):
        matches=[i for i,p in enumerate(nodes) if norm(p['q']-q)<=tol and abs(p['E']-E)<=etol]
        if len(matches)>1 or any(norm(p['q']-q)<=tol and abs(p['E']-E)>etol for p in nodes):return None
        if matches:return matches[0]
        nodes.append(dict(q=q,E=E));return len(nodes)-1
    for x in seeds:
        r=connect(o,x,settings,**kwargs);runs.append(r)
        if r['status']!='empirical_irc_agreement':continue
        a,b=r['branches'][1],r['branches'][3];i=add(a['path'][-1]['q'],a['endpoint']['E']);j=add(b['path'][-1]['q'],b['endpoint']['E']);c=r['saddle_certificate']
        if i is None or j is None or i==j:continue
        if any(sorted(e['ends'])==sorted([i,j]) and norm(e['saddle']-x)<=tol and abs(e['E_TS']-c['E'])<=etol for e in edges):continue
        edges.append(dict(ends=[i,j],saddle=np.asarray(x),E_TS=c['E'],barriers_Eh=[c['E']-nodes[i]['E'],c['E']-nodes[j]['E']],evidence='empirical_irc_agreement'))
    return dict(nodes=nodes,edges=edges,runs=runs,coverage='finite candidate set only',new_calls=o.calls-start)


def explore_transverse(o,warning,settings=Settings(),*,displacement=.03,maxiter=100,region_radius=2.):
    """Separate exploratory minimizations from a transverse warning.
    Never append them to IRC or infer dynamical branching probabilities.
    Fixed-chart only, bounded geometry and total Oracle budget.
    """
    from scipy.optimize import minimize
    if warning.get('status')!='sampled_transverse_negative':return []
    q=np.asarray(warning['q'],float);v=unit(warning['mode']);out=[]
    for sign in (-1,1):
        x=q+sign*displacement*v;start=o.calls
        try:
            # Box is a conservative bounded domain, not a constrained minimum certificate.
            half=region_radius/np.sqrt(len(q));bounds=list(zip(q-half,q+half))
            r=minimize(o.eg,x,jac=True,method='L-BFGS-B',bounds=bounds,options=dict(gtol=settings.gtol*.1,ftol=1e-15,maxiter=maxiter))
            c=fixed_certificate(o,r.x,gtol=settings.gtol,ctol=settings.ctol,h=settings.cert_h)
            out.append(dict(sign=sign,seed=x,endpoint=r.x,certificate=c,kind='exploratory_relaxation_not_irc',new_calls=o.calls-start))
        except BudgetExhausted:
            out.append(dict(sign=sign,status='budget_exhausted',kind='exploratory_relaxation_not_irc',new_calls=o.calls-start));break
    return out


def discover_network(o,a,b,offsets=(),*,opt_settings=None,irc_settings=Settings(),max_seeds=12,**kwargs):
    """Exploration precedes TS, then certified candidates are followed. Shared E/g
    cache, no hidden recomputation for identical geometry and protocol. Fixed chart.
    """
    from optts_r314 import path_seeds,explore,Settings as OptSettings
    start=o.calls
    try:
        os=opt_settings or OptSettings(gtol=irc_settings.gtol,ctol=irc_settings.ctol,h=irc_settings.cert_h)
        proposal=path_seeds(o,a,b,offsets=offsets)
        refined=explore(o,proposal['candidates'],settings=os,max_seeds=max_seeds)
        network=reaction_network(o,[r['x'] for r in refined['roots']],irc_settings,**kwargs)
        return dict(status='finite_network_completed',proposals=proposal,refinement=refined,network=network,new_calls=o.calls-start)
    except BudgetExhausted:
        return dict(status='budget_exhausted',new_calls=o.calls-start,network=None)
