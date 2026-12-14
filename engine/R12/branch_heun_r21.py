"""Adaptive mass-weighted downhill integration; not a certified global-error IRC.
Uses unnormalized gradient flow (same integral curves away from stationary points).
No steering toward any supplied minimum. Independent two-step agreement required by caller.
"""
import numpy as np
from search_r9 import chart,optimize,distance,same
from vibrations_r21 import classify
from molecular_math_r21 import molecular

def descend(o,x,c,mode,m,sign,max_step=.15,gtol=1e-5,maxiter=160,local_tol=.12):
    x=np.asarray(x,float);m=np.asarray(m,float);s=np.repeat(np.sqrt(m),3);q=x+sign*.06*mode;e,g=o.eg(q);path=[dict(x=q.tolist(),E=e)];dt=1.;status='step_limit'
    if not e<c['E']:return dict(status='not_downhill',path=path,sign=sign)
    def direction(z,g):
        _,V,s=chart(z,m);return -(V@(V.T@(g.ravel()/s)))
    for i in range(maxiter):
        if np.linalg.norm(g)<=max(5*gtol,8e-4):status='polish_zone';break
        d=direction(q,g);norm=np.linalg.norm(d)
        if norm<1e-14:status='projected_gradient_vanished';break
        h=min(dt,max_step/norm);accepted=False
        for k in range(14):
            pred=q+(h*d/s).reshape(q.shape);ep,gp=o.eg(pred);dp=direction(pred,gp);correct=q+(h*(d+dp)/(2*s)).reshape(q.shape);ec,gc=o.eg(correct)
            displacement=np.linalg.norm(s*(correct-q).ravel());err=np.linalg.norm(s*(correct-pred).ravel())
            # Euler/Heun difference and monotone energy, avoid near-cancellation/overshooting.
            if ec<e and displacement<=max_step*1.01 and err<=max(1e-7,local_tol*displacement) and d@dp>0:
                accepted=True;break
            h*=.5
        if not accepted:status='step_rejected';break
        q,e,g=correct,ec,gc;path.append(dict(x=q.tolist(),E=e,dt=h,local_error=float(err),step=float(displacement)));dt=min(h*1.6,h*max(.75,min(1.6,np.sqrt((local_tol*2/3)*displacement/max(err,1e-15)))))
    before=q.copy();gb=float(np.linalg.norm(g))
    if gb>8e-4:return dict(status='inconclusive',descent_status=status,sign=sign,path=path,pre_polish_gradient=gb)
    z,info,_=molecular(o,q,m,"minimum",gtol,maxiter=70);drift=distance(before,z);cc=info["classification"];ok=cc['kind']=='minimum' and cc['E']<c['E'] and drift[1]<.06
    return dict(status='minimum_recovered' if ok else 'inconclusive',descent_status=status,sign=sign,x=z.tolist(),classification=cc,path=path,pre_polish_gradient=gb,polish_drift_A=drift,step=max_step,local_tol=local_tol,optimizer=info)
