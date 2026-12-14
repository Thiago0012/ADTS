"""Adaptive normalized mass-weighted branch tracer; local defect, not global IRC error bound."""
import numpy as np
from search_r9 import chart,distance,same
from molecular_math_r21 import molecular


def descend(o,x,c,mode,m,sign,max_step=.15,gtol=1e-5,maxiter=160,local_tol=.12):
    x=np.asarray(x,float);m=np.asarray(m,float);s=np.repeat(np.sqrt(m),3)
    # Fixed mass-normalized kick consistent with previous reference; compare step caps separately.
    mode=np.asarray(mode,float);mode=mode/np.linalg.norm(s*mode.ravel())
    q=x+sign*.06*mode;E,g=o.eg(q);path=[dict(x=q.tolist(),E=float(E),step=.06,local_error=None)];trials=0;rejected=0;status='step_limit'
    if E>=c['E']:return dict(status='not_downhill',sign=sign,path=path,integrator='normalized_AB2_defect')
    def direction(z,gg):
        _,V,ss=chart(z,m);d=-(V@(V.T@(gg.ravel()/ss)));norm=np.linalg.norm(d);return d/norm if norm>1e-14 else None
    d=direction(q,g);prev=None;last_h=None;h=min(max_step,.06)
    for i in range(maxiter):
        if np.linalg.norm(g)<=max(5*gtol,8e-4):status='polish_zone';break
        if d is None:status='projected_gradient_vanished';break
        ok=False
        for k in range(14):
            # First step Euler, later variable-step AB2; defect from trapezoidal quadrature.
            p=h*d if prev is None else h*(d+(h/(2*last_h))*(d-prev));dis=float(np.linalg.norm(p))
            if dis>max_step*1.000001:h*=max(.25,.9*max_step/dis);continue
            y=q+(p/s).reshape(q.shape);en,gn=o.eg(y);trials+=1;dn=direction(y,gn)
            defect=float(np.linalg.norm(p-.5*h*(d+dn))) if dn is not None else dis
            if en<E and dn is not None and d@dn>0 and defect<=max(1e-7,local_tol*dis):ok=True;break
            h*=.5;rejected+=1
        if not ok:status='step_rejected';break
        prev,d=d,dn;last_h=h;q,E,g=y,en,gn
        path.append(dict(x=q.tolist(),E=float(E),step=dis,local_error=defect,arc_step=h))
        h=min(max_step,h*max(.7,min(1.5,np.sqrt((local_tol*2/3)*dis/max(defect,1e-15)))))
    before=q.copy();gb=float(np.linalg.norm(g));base=dict(sign=sign,path=path,integrator='normalized_AB2_defect',descent_status=status,pre_polish_gradient=gb,step=max_step,local_tol=local_tol,trial_evaluations=trials,rejected_trials=rejected)
    if gb>8e-4:return dict(base,status='inconclusive')
    z,info,_=molecular(o,q,m,'minimum',gtol,maxiter=70);drift=distance(before,z);cc=info['classification'];ok=cc['kind']=='minimum' and cc['E']<c['E'] and drift[1]<.06
    return dict(base,status='minimum_recovered' if ok else 'inconclusive',x=z.tolist(),classification=cc,polish_drift_A=drift,optimizer=info)


def polyline_error(a,b,x,m):
    """Symmetric maximum vertex-to-segment distance in common mass-weighted coordinates.
    A numerical comparison of sampled traces, not a bound on unsampled exact curves.
    """
    s=np.repeat(np.sqrt(m),3);A=np.array([np.asarray(x).ravel(),*[np.asarray(v['x']).ravel() for v in a['path']]])*s;B=np.array([np.asarray(x).ravel(),*[np.asarray(v['x']).ravel() for v in b['path']]])*s
    def one(P,Q):
        D=Q[1:]-Q[:-1];n=np.sum(D*D,axis=1);out=0.
        for p in P:
            t=np.clip(np.sum((p-Q[:-1])*D,axis=1)/np.maximum(n,1e-30),0,1);dist=np.linalg.norm(p-Q[:-1]-t[:,None]*D,axis=1);out=max(out,float(np.min(dist)))
        return out
    return max(one(A,B),one(B,A))


def trace(o,x,c,mode,m,sign,max_step=.15,gtol=1e-5,maxiter=160,local_tol=.12,integrator='ab2'):
    if integrator=='heun':
        from branch_heun_r21 import descend as legacy
        r=legacy(o,x,c,mode,m,sign,max_step,gtol,maxiter,local_tol);r['integrator']='unnormalized_Heun_reference';return r
    if integrator!='ab2':raise ValueError('Unknown path integrator')
    return descend(o,x,c,mode,m,sign,max_step,gtol,maxiter,local_tol)


def connectivity_audit(branches,x,m,tol=.02):
    result=dict(accepted=False,scope='nuclear downhill branch agreement, not certified IRC',path_agreement_tolerance_sqrt_amu_bohr=float(tol),path_errors_sqrt_amu_bohr=[])
    if len(branches)!=4 or not all(b['status']=='minimum_recovered' for b in branches):return dict(result,reason='missing_minimum')
    matched=all(same(np.array(branches[i]['x']),branches[i]['classification'],np.array(branches[i+2]['x']),branches[i+2]['classification']) for i in (0,1))
    distinct=not same(np.array(branches[0]['x']),branches[0]['classification'],np.array(branches[1]['x']),branches[1]['classification'])
    independent=all(len(branches[i]['path'])!=len(branches[i+2]['path']) or any(not np.array_equal(a['x'],b['x']) for a,b in zip(branches[i]['path'],branches[i+2]['path'])) for i in (0,1))
    errs=[polyline_error(branches[i],branches[i+2],x,m) for i in (0,1)]
    result.update(matched_endpoints=bool(matched),distinct_endpoints=bool(distinct),independent_discretizations=bool(independent),path_errors_sqrt_amu_bohr=errs,accepted=bool(matched and distinct and independent and max(errs)<=tol))
    return result
