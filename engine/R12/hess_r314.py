"""R31.4-HESS Q01: bounded curvature reconstruction in a fixed Euclidean chart.
Atomic units; chart coordinates may be mass-weighted. No external engine.
Conditional analytic bounds assume supplied derivative/noise bounds are valid;
ordinary SCF residuals or stencil agreement do NOT establish those bounds.
No automatic change of ADTS production optimizer or classifier.
"""
from dataclasses import dataclass
import numpy as np


def sym(a):
    return (a+a.T)*.5


def vec(x):
    a=np.asarray(x,dtype=float)
    if a.ndim!=1 or len(a)==0 or not np.isfinite(a).all():
        raise ValueError('expected finite nonempty coordinate vector')
    return a


def matrix(a,n):
    a=np.asarray(a,float)
    if a.shape!=(n,n) or not np.isfinite(a).all() or not np.allclose(a,a.T,rtol=1e-12,atol=1e-12):
        raise ValueError('expected finite symmetric model')
    return sym(a)


def nonneg(v,name):
    v=float(v)
    if not np.isfinite(v) or v<0: raise ValueError('invalid '+name)
    return v


class Oracle:
    """Per-experiment exact-coordinate memo; no reuse across protocols.
    Budget counts attempted new calls, not cache hits. Assumes immutable oracle.
    """
    def __init__(self,eg,budget=100000):
        self.fun=eg;self.budget=int(budget);self.calls=0;self.memo={}
        if self.budget<1: raise ValueError('invalid budget')
    def eg(self,x):
        x=vec(x);key=x.tobytes()
        if key not in self.memo:
            if self.calls>=self.budget: raise RuntimeError('E/g budget exhausted')
            self.calls+=1;e,g=self.fun(x.copy());g=vec(g)
            if g.shape!=x.shape or not np.isfinite(e): raise ValueError('invalid E/g')
            self.memo[key]=(float(e),g.copy())
        e,g=self.memo[key];return e,g.copy()


def hvp(eg,x,u,h):
    x=vec(x);u=vec(u);h=float(h)
    if u.shape!=x.shape or not np.isclose(np.linalg.norm(u),1,atol=1e-12,rtol=1e-12) or not np.isfinite(h) or h<=0:
        raise ValueError('HVP requires unit direction and positive step')
    return (eg(x+h*u)[1]-eg(x-h*u)[1])/(2*h)


def optimal_step(M4,eta,lo=1e-5,hi=.02):
    """Minimize M4*h²/6+eta/h over a user-declared validity interval."""
    M4=nonneg(M4,'fourth derivative bound');eta=nonneg(eta,'gradient error bound')
    if not (0<lo<=hi and np.isfinite(hi)): raise ValueError('invalid step interval')
    if M4==0:return hi
    if eta==0:return lo
    return float(np.clip((3*eta/M4)**(1/3),lo,hi))


def fd_bound(M4,eta,h):
    return nonneg(M4,'M4')*h*h/6+nonneg(eta,'eta')/h


@dataclass
class Model:
    H: np.ndarray
    rank: int
    dimension: int
    bound: float|None
    measured_bound: float|None
    complement_bound: float|None
    secant_defect: float
    status: str


def reconstruct(H0,S,Y,errors=None,complement_bound=None,rtol=1e-9):
    """S,Y: directions and corresponding approximate H*S columns.
    errors[j] bounds ||Y_j-H_true S_j|| in the Euclidean 2-norm.
    complement_bound independently bounds ||Q(H_true-H0)Q||_2.
    S may be nonorthogonal; discarded directions have no certification power.
    """
    H0=np.asarray(H0,float);n=len(H0);H0=matrix(H0,n)
    S=np.asarray(S,float);Y=np.asarray(Y,float)
    if S.ndim!=2 or S.shape[0]!=n or Y.shape!=S.shape or S.shape[1]<1 or not np.isfinite(S).all() or not np.isfinite(Y).all():raise ValueError('invalid directional samples')
    if not 0<rtol<1:raise ValueError('invalid rank tolerance')
    U,s,Vt=np.linalg.svd(S,full_matrices=False)
    if s[0]<=0:raise ValueError('zero sample rank')
    keep=s>rtol*s[0];U=U[:,keep];s=s[keep];Vt=Vt[keep,:];k=len(s)
    Z=(Y@Vt.T)/s;D=Z-H0@U
    H=sym(H0+D@U.T+U@D.T-U@sym(U.T@D)@U.T)
    defect=float(np.linalg.norm(H@U-Z,'fro'))
    measured=None;bound=None;beta=0. if k==n else complement_bound
    if beta is not None:beta=nonneg(beta,'complement bound')
    if errors is not None:
        e=np.asarray(errors,float)
        if e.shape!=(S.shape[1],) or not np.isfinite(e).all() or np.any(e<0):raise ValueError('invalid column bounds')
        # ||E V Sigma^-1||_F <= ||E||_F / sigma_min.
        transformed=float(np.linalg.norm(e)/s[-1]);measured=transformed*(1 if k==n else np.sqrt(2))
        if beta is not None:bound=float(measured+beta)
    return Model(H,k,n,bound,measured,beta,defect,'conditional_bound' if bound is not None else 'model_only')


def spectrum(model,gradient_norm=None,gradient_error=None,gtol=1e-5,ctol=1e-6):
    """Weyl intervals; positive certification requires a global error bound.
    No arbitrary index from a partial model. No electronic/chemical certification.
    """
    w=np.linalg.eigvalsh(model.H);B=model.bound
    if B is None:return dict(status='model_only',index=None,model_eigenvalues=w.tolist())
    lo=w-B;hi=w+B
    neg=int(np.sum(hi < -ctol));pos=int(np.sum(lo > ctol));unknown=len(w)-neg-pos
    stationary=None if gradient_norm is None or gradient_error is None else bool(nonneg(gradient_norm,'gradient norm')+nonneg(gradient_error,'gradient error')<=gtol)
    return dict(status='conditional_resolved' if unknown==0 else 'inconclusive',index=neg if unknown==0 else None,negative_lower_bound=neg,positive_lower_bound=pos,unresolved=unknown,stationary=stationary,eigenvalues=w.tolist(),lower=lo.tolist(),upper=hi.tolist(),error_bound=B)


def adaptive_hessian(oracle,x,H0,*,M4,eta,complement_bound=None,target=1e-5,max_directions=None,h_min=1e-5,h_max=.02,gtol=1e-5,ctol=1e-6,require_accuracy=True):
    """Probe smallest-|curvature| eigenvectors of the prior first.
    Stop only on a supplied global bound and requested accuracy/index criterion.
    If no complement bound, full rank is mandatory for a conditional bound.
    """
    x=vec(x);n=len(x);H0=matrix(H0,n);M4=nonneg(M4,'M4');eta=nonneg(eta,'eta');target=nonneg(target,'target')
    cap=n if max_directions is None else min(n,int(max_directions))
    if cap<1:raise ValueError('invalid direction budget')
    before=oracle.calls;_,g=oracle.eg(x);w,U=np.linalg.eigh(H0);U=U[:,np.argsort(abs(w),kind='stable')]
    h=optimal_step(M4,eta,h_min,h_max);err=fd_bound(M4,eta,h);Y=[];history=[]
    for k in range(1,cap+1):
        Y.append(hvp(oracle.eg,x,U[:,k-1],h))
        # Without complement evidence, intermediate eigensolves cannot certify
        # a full matrix; avoid O(n) dense decompositions.
        if complement_bound is None and k<cap:continue
        m=reconstruct(H0,U[:,:k],np.column_stack(Y),np.full(k,err),complement_bound)
        s=spectrum(m,np.linalg.norm(g),eta,gtol,ctol)
        history.append(dict(rank=k,bound=m.bound,index=s['index'],calls=oracle.calls-before))
        if m.bound is not None and s['index'] is not None and (not require_accuracy or m.bound<=target):break
    return m,dict(step=h,per_column_bound=err,new_calls=oracle.calls-before,history=history,spectrum=s,accuracy_target_met=m.bound is not None and m.bound<=target)


def complete_stencils(eg, E, g, *, h=.003, ctol=1e-6, max_stencils=5, critical=True):
    """Empirical reference at q=0 in ONE fixed Euclidean chart.

    eg accepts a displacement. Only converged, independent full stencils plus
    held-out vector probes can assign an index. No analytic remainder implied.
    """
    g=vec(g)
    h=nonneg(h,'step')
    ctol=nonneg(ctol,'ctol')
    if not h or not isinstance(max_stencils,(int,np.integer)) or max_stencils<2:
        raise ValueError('positive step and two or more complete stencils required')
    if not np.isfinite(E):raise ValueError('invalid reference energy')
    n=len(g)
    axes=np.eye(n)
    audits=[]
    def pair(u,t):
        ep,gp=eg(t*u)
        em,gm=eg(-t*u)
        y=(vec(gp)-vec(gm))/(2*t)
        if y.shape!=g.shape or not np.isfinite([ep,em,*y]).all():
            raise ValueError('invalid displaced E/g')
        scale=max(abs(ep),abs(em),abs(E),1.)
        return dict(hvp=y,d1=(ep-em)/(2*t),d2=((ep-E)+(em-E))/t**2,
                    roundoff=64*np.finfo(float).eps*scale/t**2)

    for k in range(max_stencils):
        t=h/np.sqrt(2.)**k
        cols=[pair(u,t) for u in axes]
        raw=np.column_stack([a['hvp'] for a in cols])
        A=sym(raw)
        asym=float(np.linalg.norm(raw-raw.T,2))
        row=dict(step=t,asymmetry=asym,raw=raw,symmetric=A,
                 d1=np.array([a['d1'] for a in cols]),d2=np.array([a['d2'] for a in cols]))
        audits.append(row)
        if not k:continue
        old=audits[-2]
        B=old['symmetric']
        diff=float(np.linalg.norm(A-B,2))
        delta=max(ctol,2*diff,2*asym,2*old['asymmetry'],32*np.finfo(float).eps*n*max(1.,np.linalg.norm(A,2)))
        # t_old^2/t^2 = 2. Use two independent scalar identities at no E/g cost.
        R=2*A-B
        floor=max(a['roundoff'] for a in cols)
        mismatch=max(abs(row['d2']-A.diagonal()))
        slope=max(abs(2*row['d1']-old['d1']-g))
        w,V=np.linalg.eigh(A)
        near=int(np.sum(abs(w)<=ctol+delta))
        row.update(delta=diff,indicator=delta,near=near,energy_curvature_error=mismatch,
                   energy_slope_error=slope,energy_roundoff_scale=floor)
        reason=None
        if near:reason='spectral_ambiguity'
        elif not critical:reason='critical_probes_disabled'
        elif max(diff,asym)>1e-5 and n>1:reason='stencil_not_converged'
        elif mismatch>delta+floor or slope>t*(delta+3*floor):reason='energy_gradient_disagreement'
        else:
            # Include all negative modes, both lowest modes, soft modes and
            # complete clusters at the boundary. Do not split a degenerate pair.
            count=max(min(2,n),int(np.sum(w<=10*(ctol+delta))))
            while count<n and w[count]-w[count-1]<=2*delta:count+=1
            test=t/np.sqrt(3.)
            probes=[pair(u,test) for u in V[:,:count].T]
            checks=[float(np.linalg.norm(a['hvp']-w[i]*V[:,i])) for i,a in enumerate(probes)]
            row.update(critical_step=test,critical_vectors=V[:,:count],
                       critical_residuals=checks,probes=probes)
            if max(checks)>delta:reason='critical_probe_disagreement'
            elif any(abs(p['d2']-w[i])>delta+p['roundoff'] for i,p in enumerate(probes)):
                reason='critical_energy_disagreement'
            elif n==1:
                # Only in dimension one does a single held-out HVP check the
                # entire Richardson matrix. Predict H(test) before using it.
                fit=abs(float(probes[0]['hvp'][0]*V[0,0]-(R+(A-R)/3)[0,0]))
                row['prediction_defect']=fit
                if fit<=min(1e-6,delta/4) and abs(R[0,0])>ctol+delta:
                    A=R
                    row['extrapolated']=True
                elif diff>1e-5:reason='scalar_not_asymptotic'
        row['decision']=reason or 'empirical_resolved'
        if reason is None or not critical:break
    w=np.linalg.eigvalsh(A)
    return dict(status='empirical_resolved' if reason is None else 'inconclusive',
                reason=reason,index=int(np.sum(w<0)) if reason is None else None,
                H=A,richardson_candidate=R,eigenvalues=w,indicator=delta,
                rigorous_bound=None,audits=audits)


def empirical_hessian(oracle,x,h=.003,ctol=1e-6,gtol=1e-5,max_stencils=5):
    x=vec(x)
    before=oracle.calls
    E,g=oracle.eg(x)
    if np.linalg.norm(g)>nonneg(gtol,'gtol'):
        return dict(status='nonstationary',index=None,new_calls=oracle.calls-before)
    result=complete_stencils(lambda q:oracle.eg(x+q),E,g,h=h,ctol=ctol,max_stencils=max_stencils)
    result.update(E=E,gradient_norm=float(np.linalg.norm(g)),new_calls=oracle.calls-before)
    return result


def secant_sample(a,b,ga,gb,x,*,L=None,eta=None):
    """Re-use accepted gradients as directional observations at x.
    With ||H(x)-H(y)|| <= L||x-y|| and gradient errors <= eta,
    error <= L*(||x-mid||+length/4)+2*eta/length.
    """
    a,b,ga,gb,x=map(vec,(a,b,ga,gb,x))
    if len({a.shape,b.shape,ga.shape,gb.shape,x.shape})!=1:raise ValueError('shape mismatch')
    s=b-a;d=float(np.linalg.norm(s))
    if d<1e-10:raise ValueError('secant too short')
    error=None if L is None or eta is None else nonneg(L,'L')*(np.linalg.norm(x-(a+b)/2)+d/4)+2*nonneg(eta,'eta')/d
    return s/d,(gb-ga)/d,error


def transported_prior_bound(previous_bound,L,displacement):
    """Safe drift bound in the SAME fixed Euclidean chart and protocol.
    A changing chart requires a separately justified transport and error bound.
    """
    return nonneg(previous_bound,'previous bound')+nonneg(L,'Hessian Lipschitz bound')*float(np.linalg.norm(vec(displacement)))


def residual_probe(oracle,x,H0,seed,*,h=.003,max_directions=8,holdouts=2,atol=1e-5,rng_seed=314):
    """Practical adaptive model, no unknown derivative constants assumed.
    Use the unexplained curvature (H-H0)u rather than Hu to expand the subspace.
    Fresh orthogonal holdouts are never included in the returned fit. A failed
    holdout may be promoted to training, then replaced by a fresh one.
    No global bound, no index certificate, regardless of holdout agreement.
    """
    x=vec(x);n=len(x);H0=matrix(H0,n);seed=vec(seed)
    if seed.shape!=x.shape or max_directions<1 or holdouts<1:raise ValueError('invalid probe settings')
    max_directions=min(n,int(max_directions));atol=nonneg(atol,'probe tolerance')
    rng=np.random.default_rng(rng_seed);U=[];Y=[];before=oracle.calls
    def orthogonal(v,basis):
        z=np.asarray(v,float).copy()
        for _ in range(2):
            for u in basis:z-=u*(u@z)
        q=np.linalg.norm(z);return z/q if q>1e-10 else None
    def choose(candidates,basis):
        for v in candidates:
            q=orthogonal(v,basis)
            if q is not None:return q
        return None
    model=None;probe_rows=[];pending=None
    for i in range(max_directions):
        if pending is not None:
            u,y=pending;pending=None
        else:
            candidates=([Y[-1]-H0@U[-1]] if U else [seed])+[rng.normal(size=n) for _ in range(3)]+list(np.eye(n))
            u=choose(candidates,U)
            if u is None:break
            y=hvp(oracle.eg,x,u,h)
        U.append(u);Y.append(y);model=reconstruct(H0,np.column_stack(U),np.column_stack(Y))
        if len(U)==n:break
        # Follow residual Krylov expansion when the latest correction reveals a new direction.
        r=orthogonal(y-H0@u,U)
        if r is not None and np.linalg.norm((y-H0@u)-np.column_stack(U)@(np.column_stack(U).T@(y-H0@u)))>atol and len(U)<max_directions:
            pending=(r,hvp(oracle.eg,x,r,h));continue
        probes=[];fails=[]
        for _ in range(min(holdouts,n-len(U))):
            z=choose([rng.normal(size=n) for _ in range(3)]+list(np.eye(n)),U+[p[0] for p in probes]);
            if z is None:break
            yz=hvp(oracle.eg,x,z,h);err=float(np.linalg.norm(yz-model.H@z));probes.append((z,yz,err))
            if err>atol:fails.append((z,yz,err))
        probe_rows.append(dict(rank=len(U),errors=[p[2] for p in probes],tolerance=atol))
        if not fails:break
        if len(U)<max_directions:
            z,yz,_=max(fails,key=lambda p:p[2]);pending=(z,yz)
    # If the last iteration used a training probe and no fresh holdout exists,
    # report untested rather than reusing a previous model's validation.
    latest=probe_rows[-1] if probe_rows and probe_rows[-1]['rank']==model.rank else None
    status='full_rank_model' if model.rank==n else 'sampled_agreement' if latest is not None and latest['errors'] and max(latest['errors'])<=atol else 'sampled_unresolved'
    return model,dict(status=status,rank=model.rank,dimension=n,new_calls=oracle.calls-before,probes=probe_rows,global_bound=None,index=None)
