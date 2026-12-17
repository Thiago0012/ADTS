"""ADTS OPTTS Q02: experimental, bounded local saddle refinement and seed bank.
Fixed Euclidean chart; mass-weighted molecular adapter below. No electronic backend.
All model indices are provisional; independent numerical classification required.
"""
from dataclasses import dataclass
import numpy as np
from hess_r314 import sym,hvp,residual_probe,reconstruct
from freq_r314 import chart,empirical_from_oracle

class BudgetExhausted(RuntimeError): pass
class GeometryDomainRejected(ValueError): pass

class Oracle:
    """Exact-coordinate cache for one immutable oracle/protocol, shared across seeds.
    Counts attempted new E/g calls, including failed evaluations; no hidden retries.
    """
    def __init__(self,eg,budget=10000):
        if int(budget)!=budget or budget<1:raise ValueError('positive integral budget required')
        self.fun=eg;self.budget=int(budget);self.calls=0;self.requests=0;self.memo={}
    def eg(self,x):
        x=np.ascontiguousarray(x,dtype=float)
        if not x.size or not np.isfinite(x).all():raise ValueError('invalid coordinates')
        self.requests+=1;k=(x.shape,x.tobytes())
        if k not in self.memo:
            if self.calls>=self.budget:raise BudgetExhausted('new E/g budget exhausted')
            self.calls+=1;E,g=self.fun(x.copy());g=np.asarray(g,float)
            if not np.isfinite(E) or g.shape!=x.shape or not np.isfinite(g).all():raise ValueError('invalid E/g')
            self.memo[k]=(float(E),g.copy())
        E,g=self.memo[k];return E,g.copy()

class GuardedOracle:
    def __init__(self,parent,validator):self.parent=parent;self.validator=validator;self.refused=0
    @property
    def calls(self):return self.parent.calls
    def eg(self,x):
        if not self.validator(x):self.refused+=1;raise GeometryDomainRejected('molecular geometry outside declared domain')
        return self.parent.eg(x)

class ReducedOracle:
    def __init__(self,parent,x,Q):self.parent=parent;self.x=x;self.Q=Q
    @property
    def calls(self):return self.parent.calls
    def unpack(self,q):return self.x+(self.Q@q).reshape(self.x.shape)
    def eg(self,q):
        e,g=self.parent.eg(self.unpack(q));return e,self.Q.T@g.ravel()

def norm(x):return float(np.linalg.norm(x))

def unit(v):
    v=np.asarray(v,float);n=norm(v)
    if not np.isfinite(n) or n<1e-14:raise ValueError('undefined direction')
    return v/n

def full_hessian(o,x,h):
    raw=np.column_stack([hvp(o.eg,x,u,h) for u in np.eye(x.size)])
    return sym(raw),float(np.linalg.norm(raw-raw.T,2))

def spectral_step(w,V,g,radius,mode=None,floor=1e-4):
    """Solve either residual LS TR or positive reflected quadratic TR.
    LS: (H^2+mu I)p=-Hg. No inversion of near-zero eigenvalues unchecked.
    Reflected: (|H|_floor+mu I)p=-(I-2vv^T)g.
    """
    z=V.T@g
    if mode is None:
        den=w*w;rhs=w*z
        # pseudoinverse at mu=0, regularization chosen by trust radius.
        def step(mu):
            return -V@np.divide(rhs,den+mu,out=np.zeros_like(rhs),where=(den+mu)>1e-28)
    else:
        den=np.maximum(abs(w),floor);rhs=V.T@(g-2*mode*(mode@g))
        def step(mu):return -V@(rhs/(den+mu))
    p=step(0.)
    if norm(p)<=radius:return p,0.
    lo=0.;hi=max(1.,norm(rhs)/radius)
    for _ in range(64):
        mid=(lo+hi)/2
        if norm(step(mid))>radius:lo=mid
        else:hi=mid
    return step(hi),hi

def bofill(H,s,y):
    """Symmetric indefinite PSB/SR1 interpolation, unchanged secant equation."""
    ss=s@s;r=y-H@s;rr=r@r;rs=r@s
    if ss<1e-24 or rr<1e-24:return H.copy()
    psb=(np.outer(r,s)+np.outer(s,r))/ss-rs*np.outer(s,s)/ss**2
    phi=float(np.clip(rs*rs/(ss*rr),0,1))
    # Cancel r.s algebraically, including the PSB limit at orthogonality.
    return sym(H+(1-phi)*psb+np.outer(r,r)*(rs/ss/rr))

def tracked_mode(w,V,previous,ctol=1e-6,gap=1e-4):
    """Unique model negative mode takes priority. Else follow previous subspace.
    Near-degenerate cluster is defined relative to selected eigenvalue, not chain-linked.
    """
    idx=int(np.sum(w<-ctol));prev=unit(previous)
    if idx==1:j=0;members=np.array([0])
    else:
        j=int(np.argmax(abs(V.T@prev)));members=np.flatnonzero(abs(w-w[j])<=gap*max(1.,abs(w[j])))
    U=V[:,members];v=U@(U.T@prev)
    if norm(v)<1e-12:v=V[:,j]
    v=unit(v)
    if v@prev<0:v=-v
    return v,idx,float(abs(v@prev)),members.tolist()

def fixed_certificate(o,x,gtol=1e-5,h=.003,ctol=1e-6):
    """Independent complete stencils plus noncommensurate lowest-mode checks.
    Empirical numerical evidence only; not a rigorous error bound.
    """
    E,g=o.eg(x);gn=norm(g)
    if gn>gtol:return dict(kind='unconfirmed',status='nonstationary',gradient_norm=gn,E=E)
    previous=None;audits=[]
    for k in range(3):
        step=h/np.sqrt(2.)**k;H,a=full_hessian(o,x,step);w,V=np.linalg.eigh(H);row=dict(step=step,asymmetry=a)
        kind='unconfirmed';idx=None
        if previous is not None:
            B,b=previous;delta=float(np.linalg.norm(H-B,2));cut=max(ctol,2*delta,2*a,2*b)
            row.update(delta=delta,indicator=cut)
            if np.all(abs(w)>cut):
                residuals=[norm(hvp(o.eg,x,V[:,j],step/np.sqrt(3.))-w[j]*V[:,j]) for j in range(min(2,len(w)))]
                row['critical_residuals']=residuals
                if max(residuals)<=cut:
                    idx=int(np.sum(w<0));kind='minimum' if idx==0 else 'index1' if idx==1 else 'higher_index'
        audits.append(row)
        if kind!='unconfirmed':break
        previous=(H,a)
    return dict(kind=kind,status='empirical_complete' if kind!='unconfirmed' else 'spectral_ambiguity',index=idx,E=E,gradient_norm=gn,eigenvalues=w,projected_hessian=H,unstable_mode=V[:,0] if kind=='index1' else None,global_bound=None,audits=audits)

@dataclass(frozen=True)
class Settings:
    gtol:float=1e-7
    ctol:float=1e-6
    h:float=.003
    radius:float=.25
    radius_max:float=.8
    radius_min:float=1e-7
    maxdist:float=3.
    maxiter:int=100
    max_recoveries:int=5
    reject_limit:int=2
    stall_window:int=5
    stall_ratio:float=.85
    model_defect:float=.6
    max_modes:int=6
    dense_dimension:int=12
    directional_repair:bool=True
    complete_probes:bool=True
    transverse_correction:bool=False
    escape:bool=True
    escape_step:float=.2
    max_escapes:int=3
    accept_ratio:float=.1
    def validate(self):
        for v in (self.gtol,self.ctol,self.h,self.radius,self.radius_max,self.radius_min,self.maxdist,self.model_defect,self.escape_step):
            if not np.isfinite(v) or v<=0:raise ValueError('invalid positive setting')
        if not self.radius_min<self.radius<=self.radius_max or not 0<self.accept_ratio<1 or not 0<self.stall_ratio<1:raise ValueError('invalid trust settings')
        for v in (self.maxiter,self.reject_limit,self.stall_window,self.max_modes,self.dense_dimension):
            if int(v)!=v or v<1:raise ValueError('invalid integer setting')
        if any(int(v)!=v or v<0 for v in (self.max_recoveries,self.max_escapes)):raise ValueError('invalid recovery cap')

class ProbeTable:
    """One central probe sequence in an immutable local chart, at one center."""
    def __init__(self,o,x,h):
        self.o=o;self.x=x.copy();self.h=h;self.rows=[]
    @property
    def calls(self):return self.o.calls
    def eg(self,z):
        e,g=self.o.eg(z)
        self.rows.append((z.copy(),g.copy()))
        return e,g
    def complete(self,max_extra):
        # Promote the *previous* holdouts only for constructing a new model.
        # Their old errors are retained, never recycled as validation.
        n=len(self.x)
        if not self.rows or len(self.rows)%2:return None
        k=len(self.rows)//2
        if k>=n or 2*(n-k)>max_extra:return None
        U=[];Y=[]
        for (a,ga),(b,gb) in zip(self.rows[::2],self.rows[1::2]):
            if norm((a-self.x)+(b-self.x))>1e-12*self.h:return None
            U.append((a-b)/(2*self.h));Y.append((ga-gb)/(2*self.h))
        S=np.column_stack(U)
        if norm(S.T@S-np.eye(k))>1e-10:return None
        W=np.linalg.qr(S,mode='complete')[0][:,k:]
        F=np.column_stack([S,W])
        Y.extend(hvp(self.o.eg,self.x,u,self.h) for u in W.T)
        A=np.column_stack(Y)@F.T
        skew=norm(A-A.T)
        return sym(A),dict(type='completed_central',dimension=n,rank=n,
                           promoted_pairs=k,additional_pairs=n-k,asymmetry=skew,
                           provisional=True,usable=skew<=max(1e-5,1e-3*norm(A)))


def repair(o,x,H,directions,h):
    """Select independent directions, test additivity and reciprocity at x.
    Returns a model, never a classification or a bound on the complement.
    """
    U=[]
    for a in directions:
        if a is None or norm(a)<1e-12:continue
        v=unit(a)
        for _ in range(2):
            for u in U:v-=u*(u@v)
        if norm(v)>1e-5:U.append(unit(v))
    if not U:return H,dict(usable=False,cause='no_resolved_direction')
    S=np.column_stack(U)
    Y=np.column_stack([hvp(o.eg,x,u,h) for u in U])
    z=unit(S.sum(axis=1))
    check=hvp(o.eg,x,z,h/np.sqrt(2.))
    defect=norm(check-Y@(S.T@z))
    reciprocity=np.linalg.norm(S.T@Y-Y.T@S,2)
    delta=norm(Y-H@S)
    threshold=max(1.e-5,1.e-3*norm(Y))
    ok=max(defect,reciprocity)<=threshold and delta>max(2*defect,1e-7)
    info=dict(usable=bool(ok),rank=len(U),S=S,Y=Y,nonlinearity=defect,
              reciprocity=reciprocity,threshold=threshold,prior_error=delta)
    return (reconstruct(H,S,Y).H if ok else H),info


def refine(o,x0,*,tangent=None,H0=None,initial_probe=False,settings=Settings(),verify=None,step_limit=None,region=None,admissible=None):
    """Single local search. region is an optional (center,radius) bound on trial centers.
    verify(x) must supply independent final classification of this geometry/protocol;
    default fixed_certificate. Only empirical/conditional independent evidence can pass.
    Stencils can extend beyond trial-center region; oracle must enforce physical domain.
    """
    s=settings;s.validate();x=np.asarray(x0,float).copy()
    if x.ndim!=1 or not x.size or not np.isfinite(x).all():raise ValueError('invalid fixed-chart x')
    origin=x.copy();n=x.size;before=o.calls;E=None;g=None;H=None;certificate=None
    rad=s.radius;recoveries=escapes=rejects=0;history=[];models=[];wrong=[];progress=[];last_mode=None;model_age=0;accepted=0;last_recovery_x=None;last_recovery_level=0;iterations=0;first_mode=None
    def inside(z):
        return norm(z-origin)<=s.maxdist+1e-12 and (region is None or norm(z-np.asarray(region[0]))<=region[1]+1e-12)
    if region is not None and (np.asarray(region[0]).shape!=x.shape or not np.isfinite(region[0]).all() or not np.isfinite(region[1]) or region[1]<=0):raise ValueError('invalid search region')
    if not inside(x) or (admissible is not None and not admissible(x)):raise ValueError('seed outside search region or admissible geometry domain')
    def limited(p):
        p=np.asarray(p,float);p=p*min(1.,rad/max(norm(p),1e-30))
        if step_limit is not None:
            q=np.asarray(step_limit(p.copy()),float)
            if q.shape!=p.shape or not np.isfinite(q).all() or norm(q)>norm(p)+1e-12:raise ValueError('invalid step limiter')
            p=q
        # Exact scaling along the proposed direction to the bounded search ball.
        # Do not reinterpret boundary-limited points as unconstrained stationary roots.
        for center,R in [(origin,s.maxdist)]+([] if region is None else [(np.asarray(region[0]),region[1])]):
            if norm(x+p-center)<=R+1e-12:continue
            a=float(p@p)
            if a<=1e-30:return np.zeros_like(p)
            d=x-center;b=float(d@p);slack=max(0.,R*R-float(d@d));root=np.sqrt(b*b+a*slack)
            alpha=slack/(root+b) if b>0 and root+b>0 else (root-b)/a
            p*=min(1.,max(0.,alpha))
        if admissible is not None:
            for _ in range(40):
                if admissible(x+p):break
                p*=.5
            else:return np.zeros_like(p)
        return p
    table=None
    def rebuild(reason,force=False,directions=None):
        nonlocal H,model_age,table
        table=None
        start=o.calls
        if force or n<=s.dense_dimension:
            H,a=full_hessian(o,x,s.h);diag=dict(type='full_central',asymmetry=a,rank=n)
        else:
            prior=H if H is not None else np.eye(n)*.25
            table=ProbeTable(o,x,s.h)
            model,diag=residual_probe(table,x,prior,last_mode,h=s.h,max_directions=s.max_modes if directions is None else directions,holdouts=2)
            H=model.H;diag=dict(diag,type='residual_probe')
        model_age=0;models.append(dict(reason=reason,new_calls=o.calls-start,**{k:v for k,v in diag.items() if k!='new_calls'}))
    defect_vector=None
    def recover(reason):
        nonlocal H,model_age,recoveries,rad,rejects,progress,last_recovery_x,last_recovery_level
        if recoveries>=s.max_recoveries:return False
        same=last_recovery_x is not None and np.array_equal(x,last_recovery_x)
        # Large systems: expand the residual subspace first, then full central
        # refresh if the same center remains stalled. Full-rank refresh at the
        # same geometry is never repeated as independent evidence.
        if same and last_recovery_level==2:return False
        force=n<=s.dense_dimension or same or 2*s.max_modes>=n
        # If independent probes already contradict the model, completing the
        # basis can cost no more than another residual search with two tests.
        if (s.complete_probes and not same and reason=='rejected_steps' and
                table is not None and np.array_equal(x,table.x) and
                models[-1].get('status')=='sampled_unresolved'):
            count=o.calls
            pair=table.complete(2*(2*s.max_modes+2))
            if pair is not None:
                candidate,info=pair
                models.append(dict(reason=reason,x=x.copy(),radius_before=rad,
                                   new_calls=o.calls-count,**info))
                if not info['usable'] or o.calls==count:return False
                H=candidate;model_age=0;recoveries+=1
                last_recovery_x=x.copy();last_recovery_level=2
                rad=min(s.radius_max,max(rad,min(s.radius,.125)))
                models[-1]['radius_after']=rad
                rejects=0;progress=[]
                return True
        # At most three directions plus a validation pair. For n <= 4
        # a dense central refresh costs no more than this upper envelope.
        if s.directional_repair and not same and n>4:
            count=o.calls
            candidate,info=repair(o,x,H,[v,g,defect_vector],s.h)
            models.append(dict(reason=reason,type='residual_probe',subtype='directional_check',x=x.copy(),
                               radius_before=rad,new_calls=o.calls-count,**info))
            if info['usable'] and o.calls>count:
                H=candidate;model_age=0;recoveries+=1
                rad=min(s.radius_max,max(rad,min(s.radius,.125)))
                models[-1].update(radius_after=rad)
                last_recovery_level=1;last_recovery_x=x.copy()
                rejects=0;progress=[]
                return True
            if not info['usable'] and info.get('nonlinearity',0)>info.get('threshold',0):
                return False
        start=o.calls
        recoveries+=1;rebuild(reason,force=force,directions=min(n,2*s.max_modes))
        if start==o.calls:
            models[-1]['repeat_not_independent']=True
            last_recovery_level=2;last_recovery_x=x.copy()
            return False
        last_recovery_level=2 if force else 1;last_recovery_x=x.copy()
        # Restore a bounded useful radius only AFTER refreshing the model.
        rad=min(s.radius_max,max(rad,min(s.radius,.25)))
        rejects=0;progress=[];return True
    status='iteration_limit'
    try:
        E,g=o.eg(x);seed=np.asarray(tangent,float) if tangent is not None else g.copy()
        if seed.shape!=x.shape or not np.isfinite(seed).all():raise ValueError('invalid tangent')
        if norm(seed)<1e-14:seed=np.ones(n)
        last_mode=unit(seed)
        if H0 is not None:
            H=np.asarray(H0,float).copy()
            if H.shape!=(n,n) or not np.isfinite(H).all() or not np.allclose(H,H.T):raise ValueError('invalid prior')
            H=sym(H);models.append(dict(reason='supplied_prior',type='unverified_model',new_calls=0))
            if initial_probe:rebuild('probe_supplied_prior')
        else:rebuild('initial')
        for it in range(s.maxiter+1):
            iterations=it;gn=norm(g);w,V=np.linalg.eigh(H);v,idx,overlap,cluster=tracked_mode(w,V,last_mode,s.ctol)
            if first_mode is None:first_mode=v.copy()
            if gn<=s.gtol:
                certificate=verify(x.copy()) if verify else fixed_certificate(o,x,s.gtol,s.h,s.ctol)
                kind=certificate.get('kind');evidence=certificate.get('evidence',certificate.get('status'))
                if kind=='index1' and evidence in ('empirical_complete','conditional_bound'):
                    status='index1';break
                if kind not in ('minimum','higher_index') or evidence not in ('empirical_complete','conditional_bound'):
                    status='classification_inconclusive';break
                wrong.append(dict(x=x.copy(),kind=kind,energy=E))
                if not s.escape or escapes>=s.max_escapes or it==s.maxiter:
                    status='wrong_index';break
                # Wrong stationary point: use a fresh local curvature, not the old model.
                rebuild('wrong_index_escape',force=True);w,V=np.linalg.eigh(H);v,idx,overlap,cluster=tracked_mode(w,V,last_mode,s.ctol)
                # From a minimum ascend along desired mode; from a higher index descend
                # along a negative direction OTHER than the tracked reactive direction.
                if kind=='minimum':
                    u=v;direction=1
                    if u@H@u<=s.ctol:status='wrong_index_model_disagreement';break
                else:
                    neg=np.flatnonzero(w<-s.ctol)
                    if len(neg)<2:status='wrong_index_model_disagreement';break
                    j=int(neg[np.argmin(abs(V[:,neg].T@v))]);u=V[:,j];direction=-1
                repeats=sum(norm(x-r['x'])<1e-5 for r in wrong)
                rad=min(s.radius_max,max(rad,s.escape_step*min(2.,repeats)))
                trials=[];escape_audit=[]
                for sign in (-1,1):
                    p=limited(sign*min(rad,s.escape_step*min(2.,repeats))*u)
                    if norm(p)<s.radius_min:continue
                    en,gg=o.eg(x+p);work=direction*(en-E)
                    # Choose the direction of useful curvature change, not the largest
                    # energy rise (which may lead away from every barrier). The secant
                    # is an average curvature, not a sign certificate at the trial.
                    curvature=float(p@(gg-g)/(p@p));old=float(u@H@u)
                    score=direction*(old-curvature)
                    escape_audit.append(dict(sign=sign,work=work,secant_curvature=curvature,score=score,x_trial=x+p,gradient_trial=norm(gg)))
                    if work>1e-12 and norm(gg)>s.gtol:trials.append((score,p,en,gg))
                if not trials:status='wrong_index_escape_failed';break
                _,p,en,gg=max(trials,key=lambda t:t[0]);history.append(dict(iteration=it,accepted=True,strategy='wrong_index_escape',E_before=E,E_trial=en,gradient_before=gn,gradient_trial=norm(gg),step=norm(p),radius=rad,kind=kind,x_trial=x+p,escape_trials=escape_audit))
                x=x+p;E,g=en,gg;certificate=None;escapes+=1;accepted+=1;rejects=0;progress=[];last_mode=v
                rebuild('after_wrong_index_escape',force=n<=s.dense_dimension);continue
            if it==s.maxiter:break
            # Model index is not proof; residual merit only in putative index-one region.
            strategy='residual_trust' if idx==1 else 'reflected_auxiliary'
            p,shift=spectral_step(w,V,g,rad,None if idx==1 else v)
            if idx==1:
                kkt=norm(H@(g+H@p)+shift*p)
            else:
                kkt=norm(V@(np.maximum(abs(w),1e-4)*(V.T@p))+shift*p+g-2*v*(v@g))
            complementarity=abs(shift*(norm(p)-rad))
            if max(kkt,complementarity)>1e-9*max(1.,norm(g),norm(H)*norm(g)):
                status='unresolved_trust_step';break
            proposed_norm=norm(p);p=limited(p)
            if norm(p)<s.radius_min*.1:
                if proposed_norm>=s.radius_min*.1 and (norm(x-origin)>=s.maxdist-1e-7 or (region is not None and norm(x-np.asarray(region[0]))>=region[1]-1e-7)):
                    status='search_boundary';break
                # A vanishing residual step at nonzero g may be a stationary point of ||g||².
                if recover('vanishing_step'):continue
                status='vanishing_step_nonstationary';break
            if strategy=='residual_trust':
                model=g+H@p;pred=.5*(g@g-model@model)
            else:
                vp=v*(v@p);rg=g-2*v*(v@g)
                pred=-rg@p-.5*(p@H@p-2*vp@H@vp)
                # Shrink until the same auxiliary quadratic predicts a decrease.
                for _ in range(12):
                    if pred>1e-30:break
                    p*=.5;vp=v*(v@p);pred=-rg@p-.5*(p@H@p-2*vp@H@vp)
            if pred<=1e-30:
                if recover('nonpositive_prediction'):continue
                status='nonpositive_prediction';break
            en,gg=o.eg(x+p)
            transverse=None
            if strategy=='residual_trust':
                actual=.5*(g@g-gg@gg)
                if (s.transverse_correction and actual<=s.accept_ratio*pred and
                        n>s.dense_dimension and last_recovery_x is not None):
                    # Second-order correction of a rejected linear prediction.
                    # Filter stiff positive modes. Never correct the uphill mode.
                    stiff=w>max(1e-2,4*abs(w[0]),2*np.sqrt(shift))
                    W=V[:,stiff];r=gg-g-H@p
                    transverse=dict(p=p.copy(),E=en,g=gg.copy(),predicted=pred,actual=actual,
                                    positive_rank=int(stiff.sum()),spill=norm(W.T@r),used=False)
                    if norm(W.T@r)>.7*norm(r) and norm(r)>1e-10:
                        dp=-W@((W.T@r)/w[stiff])
                        # Stay inside the original trust and geometry bounds.
                        a=limited(p+dp*min(1.,.2*norm(p)/max(norm(dp),1e-30)))
                        alpha=float(a@p/(p@p))
                        model=g+H@a+alpha**2*r
                        pred2=.5*(g@g-model@model)
                        if pred2>=.25*pred and norm(a-p)>1e-12 and norm(a-p)<=.25*norm(p):
                            e2,g2=o.eg(x+a)
                            act2=.5*(g@g-g2@g2)
                            transverse.update(corrected=a.copy(),E2=e2,g2=g2.copy(),pred2=pred2,act2=act2)
                            if act2>s.accept_ratio*pred2:
                                transverse['used']=True
                                p,en,gg,pred,actual=a,e2,g2,pred2,act2
            else:
                # Exact frozen-projector auxiliary energy: F(p)=E(x+p)-2E(x+Pp)+E(x).
                # F(0)=0. May need one additional E/g, counted in the same budget.
                if admissible is not None and not admissible(x+vp):
                    # Retain the already computed trial, but do not evaluate an
                    # inadmissible auxiliary geometry or claim a merit reduction.
                    history.append(dict(iteration=it,accepted=False,strategy=strategy,reason='auxiliary_domain',E_before=E,E_trial=en,gradient_before=gn,gradient_trial=norm(gg),step=norm(p),radius=rad,x_trial=x+p))
                    rad*=.4;rejects+=1
                    if rad<s.radius_min:status='trust_radius_exhausted';break
                    continue
                ep,_=o.eg(x+vp);actual=2*(ep-E)-(en-E)
            ratio=float(actual/pred)
            defect_vector=gg-g-H@p
            scale=max(norm(gg-g),norm(H@p))
            resolved=scale>max(1e-12,s.gtol*1e-3)
            defect=norm(defect_vector)/scale if resolved else None
            noise=64*np.finfo(float).eps*max(abs(E),abs(en),1.) if idx!=1 else 0.
            ok=bool(pred>noise and actual>noise and ratio>s.accept_ratio and (strategy=='residual_trust' or norm(gg)<=max(4*gn,.1)))
            history.append(dict(iteration=it,accepted=ok,strategy=strategy,E_before=E,E_trial=en,gradient_before=gn,gradient_trial=norm(gg),step=norm(p),radius=rad,shift=shift,ratio=ratio,predicted_reduction=float(pred),actual_reduction=float(actual),model_defect=defect,defect_resolved=resolved,step_effective=p.copy(),transverse=transverse,kkt=kkt,
                complementarity=complementarity,proposed=proposed_norm,mode_ritz=norm(H@v-v*(v@H@v)),
                lowest_gap=float(w[1]-w[0]) if n>1 else None,
                mode_gap=min((abs(w[i]-w[j]) for i in cluster for j in range(n) if j not in cluster),default=None),reason='accepted' if ok else
                ('unresolved_energy' if pred<=noise else 'merit_or_gradient'),energy_model_error=float((en-E)-(g@p+.5*p@H@p)),model_index=idx,mode_overlap=overlap,mode_cluster=cluster,x_trial=x+p))
            if ok:
                H=bofill(H,p,gg-g)
                history[-1]['secant_residual']=norm(H@p-(gg-g))
                x=x+p;E,g=en,gg;last_mode=v;accepted+=1;rejects=0;model_age+=1
                if not np.isfinite(H).all():
                    H=np.eye(n)*.25
                    if recover('nonfinite_secant_update'):continue
                    status='invalid_curvature_model';break
                if ratio>.75 and norm(p)>.7*rad:rad=min(s.radius_max,rad*1.6)
                elif ratio<.25:rad*=.65
                if strategy=='residual_trust':progress.append(norm(g));progress=progress[-(s.stall_window+1):]
                else:progress=[]
                stalled=len(progress)>s.stall_window and progress[-1]>=s.stall_ratio*progress[0]
                if norm(g)>s.gtol and (stalled or (resolved and defect>s.model_defect and model_age>=2)):
                    recover('accepted_stagnation' if stalled else 'secant_model_defect')
            else:
                rejects+=1;rad*=.4
                if rejects>=s.reject_limit or rad<s.radius_min:
                    if recover('rejected_steps' if rejects>=s.reject_limit else 'trust_radius_exhausted'):continue
            if rad<s.radius_min:status='trust_radius_exhausted';break
    except BudgetExhausted:status='budget_exhausted'
    except GeometryDomainRejected:status='geometry_domain_rejected'
    return dict(status=status,success=status=='index1',x=x,E=E,iterations=iterations,gradient_norm=norm(g) if g is not None else None,certificate=certificate,history=history,models=models,recoveries=recoveries,escapes=escapes,wrong_stationary=wrong,accepted_steps=accepted,rejected_steps=sum(not r['accepted'] for r in history),new_calls=o.calls-before,mode_model=last_mode,initial_mode=first_mode,curvature_model=H,scope='local numerical saddle evidence only; IRC pending')


def explore(o,seeds,*,settings=Settings(),max_seeds=12,neighbor_step=0.,neighbor_modes=2,failed_seed_step=0.,region=None,duplicate_tol=1e-5,energy_tol=1e-7):
    """Bounded multistart in a common fixed chart. Edges record seed ancestry only.
    No chemical connectivity claim; distinct candidates require independent local evidence.
    """
    if max_seeds<1 or neighbor_step<0 or neighbor_modes<0 or failed_seed_step<0 or duplicate_tol<=0 or energy_tol<0:raise ValueError('invalid exploration settings')
    queue=[(np.asarray(z['x'] if isinstance(z,dict) else z,float),None,'input',None,z.get('tangent') if isinstance(z,dict) else None) for z in seeds];attempts=[];roots=[];seen=[];edges=[];start=o.calls
    while queue and len(attempts)<max_seeds and o.calls<o.budget:
        z,parent,source,attempt_parent,tangent=queue.pop(0)
        if region is not None and norm(z-np.asarray(region[0]))>region[1]:continue
        if any(norm(z-y)<duplicate_tol for y in seen):continue
        seen.append(z.copy());r=refine(o,z,tangent=tangent,settings=settings,region=region);r.update(seed=z,parent=parent,source=source,attempt_parent=attempt_parent);attempts.append(r)
        if not r['success']:
            # A failed local attempt can start two bounded independent attempts,
            # once only; do not recycle the same rejected geometry or recurse.
            if failed_seed_step>0 and source!='failed_seed_retry' and r['initial_mode'] is not None and r['status'] not in ('budget_exhausted',):
                v=r['initial_mode']
                for sign in (-1,1):queue.append((z+sign*failed_seed_step*v,parent,'failed_seed_retry',len(attempts)-1,v))
            continue
        match=[i for i,t in enumerate(roots) if norm(r['x']-t['x'])<=duplicate_tol and abs(r['E']-t['E'])<=energy_tol]
        # Close geometry with inconsistent energy is not a safe duplicate (possible root change).
        ambiguous=[i for i,t in enumerate(roots) if norm(r['x']-t['x'])<=duplicate_tol and abs(r['E']-t['E'])>energy_tol]
        if ambiguous:r['identity_status']='ambiguous_energy';continue
        if match:i=match[0];r['identity_status']='duplicate'
        else:
            i=len(roots);roots.append(r);r['identity_status']='new'
            if neighbor_step>0:
                H=np.asarray(r['certificate']['projected_hessian']);w,V=np.linalg.eigh(H)
                for j in np.flatnonzero(w>settings.ctol)[:neighbor_modes]:
                    for sign in (-1,1):queue.append((r['x']+sign*neighbor_step*V[:,j],i,'transverse_seed',len(attempts)-1,V[:,0]))
        if parent is not None:edges.append(dict(parent=parent,found=i,kind='seed_ancestry_not_connectivity'))
    return dict(roots=roots,attempts=attempts,seed_edges=edges,unprocessed_seeds=len(queue),new_calls=o.calls-start,scope='finite multistart; no global coverage, no IRC edges')


def molecular_refine(o,x,masses,*,settings=Settings(),tangent_cart=None,max_epochs=4,chart_radius=.6,max_atom_step=.20,min_pair_bohr=.15,prior_factory=None,transport_prior=True):
    """Experimental bridge for immutable Cartesian E/g oracle (bohr, Eh).
    Rechart after excessive local displacement or projected stationarity without
    Cartesian stationarity. SC01 domain failures propagate, no silent fallback.
    Final classification at actual geometry uses independent FREQ Q01.
    """
    settings.validate()
    if int(max_epochs)!=max_epochs or max_epochs<1 or min(chart_radius,max_atom_step,min_pair_bohr)<=0:raise ValueError('invalid molecular chart settings')
    x=np.asarray(x,float);m=np.asarray(masses,float);origin=x.copy();before=o.calls;epochs=[];last=None;remaining=settings.maxiter;previous_Q=None;previous_H=None
    from dataclasses import replace
    def geometry_ok(z):
        z=np.asarray(z,float);return z.shape==origin.shape and np.isfinite(z).all() and min(norm(z[i]-z[j]) for i in range(len(z)) for j in range(i))>=min_pair_bohr
    guarded=GuardedOracle(o,geometry_ok)
    for epoch in range(max_epochs):
        ch=chart(x,m)
        if ch.geometry_status=='near_linear_ambiguous':return dict(status='geometry_rank_ambiguous',success=False,x=x,epochs=epochs,new_calls=o.calls-before)
        Q=ch.Q;red=ReducedOracle(guarded,x.copy(),Q)
        tangent=None if tangent_cart is None else Q.T@(ch.scale**2*np.asarray(tangent_cart).ravel())
        def limit(p):
            ma=float(np.max(np.linalg.norm((Q@p).reshape(x.shape),axis=1)));return p*min(1.,max_atom_step/max(ma,1e-30))
        def verify(q):
            z=red.unpack(q)
            if hasattr(o,'classify'):
                from integrated_r314 import Quota
                if type(o) is not Quota:raise ValueError('external molecular classification forbidden')
                return o.classify(z,m,settings.gtol,settings.ctol,settings.h)
            return empirical_from_oracle(guarded,z,m,h=settings.h,gtol=settings.gtol,ctol=settings.ctol)
        def admissible(q):
            return geometry_ok(red.unpack(q))
        prior=None if prior_factory is None else np.asarray(prior_factory(x,Q),float);transported=False
        if transport_prior and previous_H is not None and previous_Q.shape[1]==Q.shape[1]:
            T=previous_Q.T@(ch.scale[:,None]**2*Q)
            if np.linalg.svd(T,compute_uv=False)[-1]>.85:
                # Approximate transport only; the Hessian changes with geometry.
                # Preserve signed curvature and fill missing overlap with metric prior.
                C=np.eye(Q.shape[1])-T.T@T;w,V=np.linalg.eigh(sym(C));P=(V*np.sqrt(np.maximum(w,0.)))@V.T
                base=np.eye(Q.shape[1])*.25 if prior is None else prior
                prior=sym(T.T@previous_H@T+P@base@P);transported=True
        margin=settings.maxdist-norm(ch.scale*(x-origin).ravel())
        if margin<=0:break
        local_settings=replace(settings,gtol=settings.gtol/(2*np.sqrt(max(m))),maxdist=min(chart_radius,margin),maxiter=max(1,remaining))
        last=refine(red,np.zeros(Q.shape[1]),tangent=tangent,H0=prior,initial_probe=prior is not None,settings=local_settings,verify=verify,step_limit=limit,admissible=admissible)
        previous_Q=Q;previous_H=last['curvature_model'];last.update(transported_prior=transported,origin_bohr=x.copy(),chart_Q=Q,
            displacement_MW=norm(last['x']),transport_min_overlap=float(np.linalg.svd(T,compute_uv=False)[-1]) if transported else None)
        y=red.unpack(last['x']);epochs.append(last);remaining-=max(1,last['iterations']);moved=norm(ch.scale*(y-x).ravel());x=y
        if last['success'] or last['status']=='budget_exhausted' or remaining<=0:break
        if moved<.02 or norm(ch.scale*(x-origin).ravel())>=settings.maxdist:break
        if last['status'] not in ('classification_inconclusive','iteration_limit','vanishing_step_nonstationary','trust_radius_exhausted','search_boundary'):break
        if last['mode_model'] is not None:tangent_cart=(Q@last['mode_model']).reshape(x.shape)
    return dict(status=last['status'] if last else 'not_run',success=bool(last and last['success']),x=x,certificate=last['certificate'] if last else None,epochs=epochs,new_calls=o.calls-before,geometry_refusals=guarded.refused,scope='experimental mass-weighted charts; no IRC or electronic stability certificate')


def path_seeds(o,a,b,*,offsets=(),mesh=7,max_samples=21,energy_tol=2e-4,slope_tol=1e-3,seed_tol=1e-4):
    """Finite direct E/g path probes plus local Hermite candidate suggestions.
    Offsets define parabolic transverse paths, not relaxed MEPs. Each proposed
    maximum is evaluated by the true oracle before admission. No missing-peak bound.
    May raise BudgetExhausted; caller retains memo and attempted calls.
    """
    from scipy.interpolate import CubicHermiteSpline
    a=np.asarray(a,float);b=np.asarray(b,float);d=b-a
    if a.ndim!=1 or b.shape!=a.shape or not np.isfinite([a,b]).all() or norm(d)<1e-10:raise ValueError('invalid path endpoints')
    if int(mesh)!=mesh or int(max_samples)!=max_samples or not 3<=mesh<=max_samples or min(energy_tol,slope_tol,seed_tol)<=0:raise ValueError('invalid path sampling')
    before=o.calls;paths=[];candidates=[]
    for off0 in [np.zeros_like(a),*offsets]:
        off=np.asarray(off0,float)
        if off.shape!=a.shape or not np.isfinite(off).all():raise ValueError('invalid offset')
        off=off-d*(off@d)/(d@d)
        def position(t):return a+t*d+4*t*(1-t)*off
        def sample(t):
            if t not in samples:
                x=position(t);E,g=o.eg(x);samples[t]=dict(t=t,x=x,E=E,slope=float(g@(d+4*(1-2*t)*off)),gradient_norm=norm(g))
            return samples[t]
        samples={};queue=[];checks=[]
        ts=list(np.linspace(0,1,mesh));[sample(t) for t in ts]
        queue=[(l,r) for l,r in zip(ts[:-1],ts[1:])]
        while queue and len(samples)<max_samples:
            l,r=queue.pop(0);mid=.5*(l+r)
            if not l<mid<r:
                checks.append(dict(left=l,right=r,status='floating_interval_limit'));continue
            L=sample(l);R=sample(r);M=sample(mid)
            sp=CubicHermiteSpline([l,r],[L['E'],R['E']],[L['slope'],R['slope']]);err=abs(float(sp(mid))-M['E']);ds=abs(float(sp(mid,1))-M['slope'])*(r-l)
            checks.append(dict(left=l,right=r,energy_error=err,scaled_slope_error=ds))
            if err>energy_tol or ds>slope_tol:queue.extend([(l,mid),(mid,r)])
        S=[samples[t] for t in sorted(samples)];proposed=[]
        for L,M,R in zip(S[:-2],S[1:-1],S[2:]):
            if M['E']>=max(L['E'],R['E']):proposed.append((M['t'],'sampled_maximum'))
        for L,R in zip(S[:-1],S[1:]):
            l,r=L['t'],R['t'];sp=CubicHermiteSpline([l,r],[L['E'],R['E']],[L['slope'],R['slope']])
            for t in sp.derivative().roots(extrapolate=False):
                if l+1e-10<t<r-1e-10 and sp(t,2)<0:proposed.append((float(t),'Hermite_proposal'))
        for t,source in proposed:
            z=position(t)
            if any(norm(z-c['x'])<=seed_tol for c in candidates):continue
            E,g=o.eg(z);candidates.append(dict(x=z,E=E,gradient_norm=norm(g),t=t,path=len(paths),source=source))
        paths.append(dict(offset=off,samples=S,checks=checks,unresolved_intervals=queue))
    # Prefer small true gradient; don't discard competing maxima solely on energy.
    candidates.sort(key=lambda r:r['gradient_norm'])
    return dict(paths=paths,candidates=candidates,new_calls=o.calls-before,scope='sampled paths; no MEP, IRC or coverage certificate')


def portfolio_refine(o,x0,*,legacy_local,tangent=None,settings=Settings(),H0=None,verify=None):
    """Conservative opt-in second policy, from ORIGINAL seed after P01 failure.
    Shared immutable oracle/cache and hard budget. Never accepts on model index.
    Legacy callback must be the preserved R22 fixed-chart local policy; native
    dispatch is not changed. No geometric restrictions other than maxdist here;
    molecular users should supply the guarded/reduced oracle and final verifier.
    """
    before=o.calls;x0=np.asarray(x0,float);s=settings
    first=refine(o,x0,tangent=tangent,H0=H0,settings=s,verify=verify)
    if first['success'] or first['status'] in ('budget_exhausted','geometry_domain_rejected'):
        return dict(status=first['status'],success=first['success'],selected='P01' if first['success'] else None,x=first['x'],certificate=first['certificate'],attempts=[dict(policy='P01',result=first)],new_calls=o.calls-before)
    start=o.calls;old=None;cc=None
    try:
        old=legacy_local(o.eg,x0,'index1',tangent=tangent,H0=H0,gtol=s.gtol,maxiter=s.maxiter,radius=s.radius,maxdist=s.maxdist,h=s.h,max_modes=s.max_modes,surrogate=False)
        z=np.asarray(old['x'],float)
        cc=verify(z) if verify else fixed_certificate(o,z,s.gtol,s.h,s.ctol)
        kind=cc.get('kind');evidence=cc.get('evidence',cc.get('status'));ok=bool(kind=='index1' and evidence in ('empirical_complete','conditional_bound') and norm(z-x0)<=s.maxdist+1e-12)
        status='index1' if ok else 'both_policies_unconfirmed'
    except BudgetExhausted:ok=False;status='budget_exhausted';z=first['x']
    except GeometryDomainRejected:ok=False;status='geometry_domain_rejected';z=first['x']
    second=dict(policy='R22_fallback',status=status,raw_result=old,certificate=cc,new_calls=o.calls-start)
    return dict(status=status,success=ok,selected='R22_fallback' if ok else None,x=z if ok else first['x'],certificate=cc if ok else first['certificate'],attempts=[dict(policy='P01',result=first),second],new_calls=o.calls-before)
