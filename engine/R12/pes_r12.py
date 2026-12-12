"""Adaptive one-dimensional traces embedded in a fixed Euclidean chart.
Not a global PES reconstruction or a certificate of missing peaks.
Each sample is a direct evaluation of the declared oracle, not a fitted energy.
"""
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import null_space
from scipy.interpolate import CubicHermiteSpline
from saddle_reference import trust_step

class Cached:
    def __init__(self,eg,budget=10000):self.fun=eg;self.budget=budget;self.calls=0;self.memo={}
    def eg(self,x):
        x=np.asarray(x,dtype=np.float64);k=x.tobytes()
        if k not in self.memo:
            if self.calls>=self.budget:raise RuntimeError('evaluation budget exhausted')
            self.calls+=1;e,g=self.fun(x);g=np.asarray(g,float)
            if not np.isfinite(e) or not np.isfinite(g).all() or g.shape!=x.shape:raise ValueError('invalid oracle result')
            self.memo[k]=float(e),g.copy()
        return self.memo[k]

def hessian(eg,x,h=.002):
    a=np.column_stack([(eg(x+h*v)[1]-eg(x-h*v)[1])/(2*h) for v in np.eye(len(x))]);return (a+a.T)/2,float(np.linalg.norm(a-a.T,2))

def certificate(eg,x,gtol=1e-5,h=.002,ctol=1e-6):
    e,g=eg(x);A,a=hessian(eg,x,h);audits=[]
    for k in range(6):
        h/=2;B,b=hessian(eg,x,h);w,V=np.linalg.eigh(B);delta=float(np.linalg.norm(A-B,2));cut=max(ctol,2*delta,a,b);index=int(np.sum(w<-cut));near=int(np.sum(abs(w)<=cut));audits.append(dict(step=h,delta=delta,cut=cut,near=near))
        if near==0 or h<=3.125e-5:break
        A,a=B,b
    stationary=bool(np.linalg.norm(g)<=gtol and near==0)
    return dict(E=e,gradient_norm=float(np.linalg.norm(g)),index=index,near_zero=near,eigenvalues=w.tolist(),projected_hessian=B.tolist(),cut=cut,hessian_step_error=delta,asymmetry=max(a,b),hessian_audits=audits,kind=('index1' if index==1 else 'minimum' if index==0 else 'higher_index') if stationary else 'unconfirmed'),V[:,0]

def psb_update(H,s,y):
    # Powell symmetric Broyden satisfies the secant equation, indefinite allowed.
    r=y-H@s;ss=s@s
    if ss<1e-20:return H
    B=H+(np.outer(r,s)+np.outer(s,r))/ss-(r@s)*np.outer(s,s)/ss**2
    return (B+B.T)/2

def refine(eg,x0,tangent,gtol=1e-6,maxiter=35,radius=.25,maxdist=2.,refresh=5):
    """Local root refinement, PSB with actual residual check; bounded exploratory mode following outside index 1.
    No stationary point accepted on updated Hessian alone. No unconditional acceptance of wrong index.
    """
    x=np.array(x0,float);start=x.copy();e,g=eg(x);H,_=hessian(eg,x);nH=1;hist=[];vold=np.array(tangent,float);vold/=max(np.linalg.norm(vold),1e-30);accepted=0;rejected=0
    for it in range(maxiter):
        w,V=np.linalg.eigh(H);idx=int(np.argmax(abs(V.T@vold)));v=V[:,idx];v*=1 if v@vold>=0 else -1
        index1=w[0]<-1e-6 and (len(w)==1 or w[1]>1e-6)
        if np.linalg.norm(g)<=gtol:
            c,mode=certificate(eg,x,gtol)
            return dict(x=x.tolist(),classification=c,history=hist,exact_hessians=nH+1+len(c['hessian_audits']),status=c['kind'])
        if index1:
            v=V[:,0];p,_=trust_step(H,g,radius);model=g+H@p;pred=(g@g-model@model)/2;strategy='residual'
        else:
            # Choose direction with strongest overlap to a path tangent. Reflected gradient
            # may ascend out of convex region, but only within bounded search radius.
            gv=V.T@g;den=np.maximum(abs(w),.02);step=-gv/den;step[idx]*=-1;p=V@step
            if np.linalg.norm(p)>radius:p*=radius/np.linalg.norm(p)
            gr=g-2*v*(v@g);pred=-gr@p;strategy='mode_follow'
        if np.linalg.norm(p)<1e-12 or np.linalg.norm(x+p-start)>maxdist:break
        en,gn=eg(x+p)
        if strategy=='residual':
            ratio=(g@g-gn@gn)/(2*pred) if pred>1e-30 else -1;ok=ratio>.1
        else:
            # Fixed-mode work along the step (trapezoidal approximation): heuristic merit,
            # not a global scalar potential. Reject reversals and large residual explosion.
            grn=gn-2*v*(v@gn);ratio=-(gr+grn)@p/(2*max(pred,1e-30));ok=ratio>.15 and np.linalg.norm(gn)<=max(4*np.linalg.norm(g),.1)
        hist.append(dict(strategy=strategy,accepted=bool(ok),ratio=float(ratio),gradient=float(np.linalg.norm(g)),radius=radius,eigenvalues=w.tolist(),step=float(np.linalg.norm(p))))
        if ok:
            H=psb_update(H,p,gn-g);x=x+p;e,g=en,gn;vold=v;accepted+=1;rejected=0
            if accepted%refresh==0 or strategy=='mode_follow':H,_=hessian(eg,x);nH+=1
            if ratio>.75:radius=min(.35,radius*1.5)
        else:
            radius*=.5;rejected+=1
            if rejected%2==0:H,_=hessian(eg,x);nH+=1
        if radius<1e-7:break
    c,_=certificate(eg,x,gtol);return dict(x=x.tolist(),classification=c,history=hist,exact_hessians=nH+1+len(c['hessian_audits']),status=c['kind'])

def trace(eg,a,b,offset=None,initial=5,max_samples=17,etol=2e-4,dtol=.12,relax=True,gtol=2e-5,trust=.65,on_sample=None):
    """Fixed progress hyperplanes, adaptive sampling by Hermite discrepancy.
    One branch only; use several offsets, preserve unrelaxed trace as separate option.
    Midpoints have true energies; finite samples cannot certify unseen peaks.
    """
    a,b=np.asarray(a,float),np.asarray(b,float);d=b-a;length=np.linalg.norm(d)
    if length<1e-10:raise ValueError('coincident endpoints')
    u=d/length;W=null_space(u[None,:]);off=np.zeros_like(a) if offset is None else np.asarray(offset,float);off=off-u*(off@u);samples={};checks=[]
    def sample(t):
        if t in samples:return samples[t]
        center=a+t*d;seed=center+4*t*(1-t)*off;z=seed.copy()
        if relax and 0<t<1 and W.shape[1]:
            def fg(q):
                x=seed+W@q;e,g=eg(x);return e,W.T@g
            r=minimize(fg,np.zeros(W.shape[1]),jac=True,method='L-BFGS-B',bounds=[(-trust/np.sqrt(W.shape[1]),trust/np.sqrt(W.shape[1]))]*W.shape[1],options={'gtol':gtol*.1,'ftol':1e-14,'maxiter':60});z=seed+W@r.x
        e,g=eg(z);p=float(np.linalg.norm(g-u*(g@u)));samples[t]=dict(t=t,x=z.tolist(),E=e,slope=float(g@(d if relax else d+4*(1-2*t)*off)),perp=p,gradient=float(np.linalg.norm(g)),relaxed=bool(p<=gtol));
        if on_sample:on_sample(samples[t])
        return samples[t]
    if initial<3 or max_samples<initial:raise ValueError('invalid mesh budget')
    # Uniform floor + mandatory direct midpoint checks. Reuse each midpoint as a sample.
    ts=list(np.linspace(0,1,initial));[sample(float(t)) for t in ts]
    queue=[]
    for l,r in zip(ts[:-1],ts[1:]):queue.append((float(l),float(r),float('inf')))
    unresolved=[]
    while queue and len(samples)<max_samples:
        queue.sort(key=lambda q:(q[2],q[1]-q[0]),reverse=True);l,r,_=queue.pop(0);m=(l+r)/2;L,R=samples[l],samples[r];sp=CubicHermiteSpline([l,r],[L['E'],R['E']],[L['slope'],R['slope']]);M=sample(m);err=abs(M['E']-float(sp(m)));ds=abs(M['slope']-float(sp(m,1)))*(r-l);bad=max(err,ds/8);checks.append(dict(left=l,right=r,mid=m,error=err,scaled_slope_error=ds,perp=M['perp']))
        # If transverse minimization is incomplete, slope is NOT derivative of a relaxed path.
        if bad>etol or (r-l)>dtol or (relax and not M['relaxed']):
            queue.extend([(l,m,max(bad/etol,(r-l)/dtol)),(m,r,max(bad/etol,(r-l)/dtol))])
    unresolved=[(l,r) for l,r,_ in queue];S=[samples[t] for t in sorted(samples)];peaks=[]
    # Predict maxima on local Hermite pieces; verify all selected geometries through actual oracle.
    for i,(L,R) in enumerate(zip(S[:-1],S[1:])):
        if relax and (not L['relaxed'] or not R['relaxed']):continue
        sp=CubicHermiteSpline([L['t'],R['t']],[L['E'],R['E']],[L['slope'],R['slope']]);roots=sp.derivative().roots(extrapolate=False)
        for t in roots:
            if L['t']+1e-9<t<R['t']-1e-9 and sp(t,2)<0:
                f=(t-L['t'])/(R['t']-L['t']);x=(1-f)*np.array(L['x'])+f*np.array(R['x']);e,g=eg(x);peaks.append(dict(t=float(t),x=x.tolist(),E=e,predicted_E=float(sp(t)),gradient=float(np.linalg.norm(g)),source='Hermite_verified_geometry'))
    for i in range(1,len(S)-1):
        if S[i]['E']>=max(S[i-1]['E'],S[i+1]['E']):peaks.append(dict(S[i],source='sampled_maximum'))
    if not peaks:peaks=[dict(max(S[1:-1],key=lambda z:z['E']),source='fallback_highest_interior')]
    peaks.sort(key=lambda z:(z['gradient'], -z['E']));return dict(samples=S,checks=checks,unresolved=unresolved,peaks=peaks,relax=relax,disclaimer='Sampled trace only; not global PES or MEP certificate.')
