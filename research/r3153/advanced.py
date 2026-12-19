"""Budgeted local models. The independent certificate always owns the index."""
import numpy as np
from numpy.linalg import norm
from optts_r314 import (unit,bofill,full_hessian,spectral_step,tracked_mode,
    GeometryDomainRejected,BudgetExhausted,ReducedOracle,fixed_certificate)
from hess_r314 import hvp
from freq_r314 import chart
from internal_chart import Internal

def multisecant(H,pairs):
    S,Y=(np.column_stack(cols) for cols in zip(*pairs))
    U,a,V=np.linalg.svd(S,full_matrices=False)
    keep=a>max(1e-7,a[0]*1e-5)
    if not keep.any():return H,0,None
    U=U[:,keep]
    D=(Y@V[keep].T)/a[keep]-H@U
    C=U.T@D
    B=H+D@U.T+U@D.T-U@((C+C.T)/2)@U.T
    defect=norm(B@S-Y)/max(1e-14,norm(Y))
    return (B+B.T)/2,len(C),float(defect)

def controlled(o,z):
    try:return o.eg(z)
    except RuntimeError as err:
        if str(err).startswith(('SCF failed residual=','SCF solution fails Aufbau')):
            raise GeometryDomainRejected(str(err)) from err
        raise
    except ValueError as err:
        if str(err).startswith(('SC02 no regular','SC01 rank-deficient','Nuclear collision')):
            raise GeometryDomainRejected(str(err)) from err
        raise

def local(o,z,log,*,prior=None,variant='combined',h=.003,verify=None,
          limit=lambda p:p,retract=None,gtol=1e-5,ctol=1e-6,maxiter=28):
    """One fixed tangent chart, never transport a secant across epochs."""
    memory=variant in ('combined','fifo','memory')
    recover=variant in ('combined','fifo','recovery')
    start=z.copy();v=None if prior is None or norm(prior)<1e-12 else unit(prior)
    rad=.20;H=None;pairs=[];repairs=0;escapes=0;cool=-2;rejects=0;err=None
    def note(event,**d):log.append(dict(action=event,calls=int(o.calls),**d))
    def result(status,**d):return dict(status=status,z=z,**d)
    def assess(y):
        if norm(y-start)>1.25:raise GeometryDomainRejected('chart reach')
        return controlled(o,y)
    for it in range(maxiter):
        E,g=assess(z)
        if norm(g)<=gtol:
            c=verify(z) if verify else fixed_certificate(o,z,gtol,h,ctol)
            note('independent',kind=c['kind'],gnorm=norm(g))
            if c['kind']=='index1':return result('index1',certificate=c)
            if c['kind'] in ('minimum','higher_index') and not recover:return result(c['kind'])
            if c['kind'] not in ('minimum','higher_index') and norm(g)<1e-11:
                return result('unresolved')
        if H is None:
            H,errH=full_hessian(o,z,h)
            note('central_model',asymmetry=errH)
            if errH>1e-5:
                small,second=full_hessian(o,z,h/2)
                note('refine_asymmetry',fine=second,change=norm(small-H))
                if second>1e-5 or second>.4*errH:return result('inconsistent_model')
                H=(4*small-H)/3
            pairs=[]
        w,V=np.linalg.eigh(H)
        idx=int(sum(w < -ctol))
        previous=v
        if v is None:v=V[:,0]
        v,_,_,_=tracked_mode(w,V,v,ctol)
        overlap=abs(v@previous) if previous is not None else 1.
        reason=('radius_collapse' if rad<.003 else 'mode_ambiguous' if overlap<.65
                else 'soft_interval' if np.min(abs(w))<=ctol else
                'bad_secant' if rejects>=2 else None)
        if recover and reason and repairs<2 and it-cool>=2:
            dirs=[v]
            if reason=='soft_interval':dirs=[V[:,np.argmin(abs(w))]]
            if reason=='mode_ambiguous':dirs.append(previous)
            if err is not None and norm(err)>1e-9:dirs.append(unit(err))
            probes=[]
            for u in dirs[:2]:
                for r,_ in probes:u=u-r*(u@r)
                if norm(u)<1e-6:continue
                u=unit(u)
                a,b=[hvp(o.eg,z,u,k) for k in (h,h/2)]
                trunc=norm(a-b)
                noise=32*np.finfo(float).eps*max(1.,abs(E))/h**2
                d2=(o.eg(z+.5*h*u)[0]+o.eg(z-.5*h*u)[0]-2*E)/(.5*h)**2
                y=(4*b-a)/3
                note('selective_hvp',cause=reason,step=h/2,defect=trunc,energy_defect=abs(d2-y@u),
                     ritz_residual=norm(y-u*(y@u)),direction=u)
                if abs(d2-y@u)>max(5e-5,5*trunc+noise):return result('unresolved_curvature')
                probes.append((u,y))
            H,_,defect=multisecant(H,probes)
            if defect is not None and defect>.1:return result('incompatible_probes')
            pairs=[];cool=it;repairs+=1;rejects=0;rad=max(rad,.05)
            continue
        if recover and (idx>1 or (idx==0 and (norm(g)<gtol or rejects>=1))) and escapes<2:
            # Preserve the ascent direction and leave along a distinct negative mode.
            if idx>1:
                candidates=np.argsort(abs(V[:,:idx].T@v))
                u=V[:,candidates[0]]
            else:u=v
            options=[]
            for sign in (-1,1):
                for k in range(1,6):
                    p=limit(sign*.20*u)*k
                    try:en,gn=assess(z+p)
                    except GeometryDomainRejected as ex:
                        note('domain_child',sign=sign,reason=str(ex));break
                    slope=sign*(gn@u)
                    correct=(slope>=0 if idx>1 else slope<=0)
                    score=-abs(slope)-.1*norm(gn)+int(correct)
                    options.append((score,z+p))
                    note('transverse_child' if idx>1 else 'minimum_child',sign=sign,
                         step=norm(p),slope=slope,score=score,position=z+p)
                    if correct:break
            if not options:return result('domain_children')
            z=max(options,key=lambda a:a[0])[1];escapes+=1
            H=None;rejects=0;err=None;continue
        p,mu=spectral_step(w,V,g,rad,None if idx==1 else v)
        p=limit(p)
        if retract is not None and norm(p)>.03:
            try:
                proposed=retract(z,p)
                if norm(proposed)<=rad*(1+1e-10) and norm(limit(proposed)-proposed)<1e-10:
                    p=proposed;note('internal_return',step=norm(p))
            except (ValueError,np.linalg.LinAlgError):
                pairs=[];note('cartesian_return')
        pred=.5*(g@g-norm(g+H@p)**2)
        floor=max(1.e-24,1e-12*g@g)
        if norm(p)<1e-11 or (idx==1 and pred<=floor):
            note('unrepresented_residual',pred=pred,remaining=norm(g+H@p))
            return result('unresolved_residual')
        try:e1,g1=assess(z+p)
        except GeometryDomainRejected as ex:
            note('scf_domain_backoff',why=str(ex),radius=rad)
            rad*=.4;rejects+=1
            if rejects>=4:return result('domain_rejected')
            continue
        y=g1-g;err=y-H@p
        real=.5*(g@g-g1@g1)
        rho=float(real/pred) if pred>floor else None
        # In a convex patch a step up the chosen mode may increase the residual.
        uphill=(idx==0 and (v@g)*(v@g1)>=0 and (p@v)*(g@v)>0
                and norm(err)<.5*max(norm(y),1e-12))
        accept=(rho is not None and rho>.08 and real>floor) or uphill
        note('trial',iteration=it,gnorm=norm(g),spectrum=w,model_index=idx,rho=rho,pred=pred,
             trust=rad,mu=mu,accepted=bool(accept),overlap=overlap,step=norm(p),
             error=norm(err),projected_residual=norm(g+H@p))
        if accept:
            z=z+p;rejects=0
            if rho is not None and rho>.75:rad=min(.2,1.6*rad)
            if rho is not None and rho<.3:rad=max(.001,.6*rad)
            B=bofill(H,p,y)
            if memory:
                pairs=(pairs+[(p,y)])[-4:]
                if len(pairs)>1:
                    M,rank,defect=multisecant(B,pairs)
                    use=rank>1 and defect<.04 and norm(M-B)<.4*max(norm(B),1e-12)
                    note('memory',used=bool(use),rank=rank,defect=defect)
                    if use:B=M
                    else:pairs=pairs[-1:]
            H=B
        else:
            rejects+=1;rad*=.4
            if rejects>=5 or rad<1e-5:return result('collapsed')
    return result('iteration_limit')
