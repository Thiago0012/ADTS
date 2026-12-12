"""B03 experimental solver. All coordinates use a fixed Euclidean metric.
Local refinement, not exhaustive discovery; no reference saddle positions used.
"""
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.linalg import eigh

class Oracle:
    def __init__(self, f, H=None, h=1e-4):
        self.f=f; self.H=H; self.h=h; self.ng=0; self.nh=0; self.nhv=0
    def g(self,x):
        self.ng+=1; return np.asarray(self.f(x),float)
    def hv(self,x,v):
        self.nhv+=1; n=np.linalg.norm(v)
        if n==0: return np.zeros_like(v)
        u=v/n; h=self.h
        return n*(self.g(x+h*u)-self.g(x-h*u))/(2*h)
    def dense(self,x,fd=False):
        if not fd and self.H is not None:
            self.nh+=1; H=self.H(x)
        else: H=np.column_stack([self.hv(x,v) for v in np.eye(len(x))])
        return (H+H.T)/2
    def counts(self):return dict(gradients=self.ng,hessians=self.nh,hvp=self.nhv)

def modes(H, old=None, gap=1e-5):
    w,V=eigh(H); idx=np.where(w-w[0]<=gap)[0]; U=V[:,idx]
    v=V[:,0] if old is None else U@(U.T@old)
    if np.linalg.norm(v)<1e-12:v=V[:,0]
    v/=np.linalg.norm(v)
    if old is not None and v@old<0:v=-v
    return w,v,len(idx)

def trust_step(H,g,rho):
    """min 1/2 ||g+H p||^2 subject to ||p||<=rho (exact symmetric model)."""
    w,V=eigh(H); b=V.T@g
    def p(mu):
        den=w*w+mu; return -V@np.divide(w*b,den,out=np.zeros_like(w),where=den>1e-30)
    s=p(0.)
    if np.linalg.norm(s)<=rho:return s,0.
    lo=0.; hi=max(1.,np.max(w*w))
    while np.linalg.norm(p(hi))>rho:hi*=2
    for _ in range(60):
        mid=(lo+hi)/2
        if np.linalg.norm(p(mid))>rho:lo=mid
        else:hi=mid
    return p(hi),hi

class MatvecBudgetExceeded(Exception): pass

def krylov(x,g,o,k=12,budget=None):
    """Low modes via iterative symmetric eigensolver + gradient Krylov subspace.
    Finite differences are approximate linear operators; final full validation separate.
    """
    n=len(x); begin=o.nhv
    def matvec(v):
        if budget is not None and o.nhv-begin>=budget:raise MatvecBudgetExceeded('HVP budget reached')
        return o.hv(x,v)
    op=LinearOperator((n,n),matvec=matvec,dtype=float)
    w,U=eigsh(op,k=2,which='SA',v0=np.random.default_rng(123).normal(size=n),tol=1e-8,maxiter=300)
    order=np.argsort(w); w=w[order]; U=U[:,order]
    residuals=np.array([np.linalg.norm(op@U[:,i]-w[i]*U[:,i]) for i in range(2)])
    Q=U.copy(); v=g.copy()
    while Q.shape[1]<min(k,n):
        for _ in range(2):v-=Q@(Q.T@v)
        norm=np.linalg.norm(v)
        if norm<1e-12:break
        v/=norm;Q=np.column_stack([Q,v]);v=op@v
    HQ=np.column_stack([op@q for q in Q.T]); A=(Q.T@HQ+HQ.T@Q)/2
    return w,U,residuals,Q,HQ,A

def refine(o,x0,method='dense',rho=.2,maxiter=80,gtol=1e-8,ctol=1e-6,maxdist=1.,k=12):
    x=np.asarray(x0,float).copy();start=x.copy();g=o.g(x);history=[];last=None
    def result(status,**extra):return dict(status=status,x=x.tolist(),gradient=float(np.linalg.norm(g)),iterations=len(history),history=history,**o.counts(),**extra)
    for it in range(maxiter+1):
        reduced=method in ('krylov','hybrid') and len(x)>2
        if reduced:
            try:w,U,res,Q,HQ,A=krylov(x,g,o,k,budget=max(12,len(x)//2) if method=='hybrid' else None)
            except Exception as e:
                if method!='hybrid':return result('eigensolver_failure',detail=str(e))
                reduced=False;method='fd' if o.H is None else 'dense'
        if reduced:
            ambiguity=max(ctol,3*float(max(res))); v=U[:,0]
            model=lambda p: g+HQ@p
        else:
            H=o.dense(x,method in ('fd','hybrid') and o.H is None);w,v,_=modes(H,last);ambiguity=ctol;Q=np.eye(len(x));A=H;model=lambda p:g+H@p
        last=v
        index1=w[0]<-ambiguity and w[1]>ambiguity
        if np.linalg.norm(g)<=gtol:
            if not index1:return result('wrong_index_or_ambiguous',eigenvalues=w[:2].tolist())
            # Strict verification on full supplied analytic Hessian or full FD.
            H=o.dense(x,method!='dense' and o.H is None) if reduced or method!='hybrid' else H;ev=eigh(H,eigvals_only=True)
            status='saddle' if ev[0]<-ctol and ev[1]>ctol else 'wrong_index_or_ambiguous'
            return result(status,eigenvalues=ev[:2].tolist())
        if not index1:return result('outside_index1_region',eigenvalues=w[:2].tolist())
        if it==maxiter:break
        # Reduced trust-region least squares uses full projected residual HQ, not just Q^T H Q.
        if reduced:
            B=HQ; uu,ss,vt=np.linalg.svd(B,full_matrices=False); bb=uu.T@g
            def step(mu):return -vt.T@np.divide(ss*bb,ss*ss+mu,out=np.zeros_like(ss),where=ss*ss+mu>1e-30)
            p=step(0.);mu=0.
            if np.linalg.norm(p)>rho:
                lo=0.;hi=max(1.,ss[0]**2)
                while np.linalg.norm(step(hi))>rho:hi*=2
                for _ in range(60):
                    mid=(lo+hi)/2
                    if np.linalg.norm(step(mid))>rho:lo=mid
                    else:hi=mid
                p=step(hi);mu=hi
        else:p,mu=trust_step(A,g,rho)
        s=Q@p;xn=x+s;pred=.5*(g@g-model(p)@model(p))
        if np.linalg.norm(xn-start)>maxdist or pred<=0:
            ratio=-1.;accept=False
        else:
            gn=o.g(xn);ratio=(g@g-gn@gn)/(2*pred);accept=ratio>.1
        history.append(dict(rho=rho,ratio=float(ratio),accepted=bool(accept),step=float(np.linalg.norm(s)),gradient=float(np.linalg.norm(g)),mu=float(mu),min_modes=w[:2].tolist(),reduced=bool(reduced)))
        if accept:x=xn;g=gn
        if ratio<.25:rho*=.25
        elif ratio>.75 and np.linalg.norm(s)>.8*rho:rho=min(.5,2*rho)
        if rho<1e-10:return result('radius_exhausted')
    return result('iteration_limit')

def seeded_search(o,x0,mode,amplitudes=(.05,.15,.35,.65,1.0),**kw):
    """A bounded two-sided escape from a convex or ambiguous region.
    Evaluate geometry seeds in order; return all verified saddles, deduplicated.
    No guarantee of reaching a basin boundary, especially in multi-step mechanisms.
    """
    v=np.asarray(mode,float); v/=np.linalg.norm(v);out=[];runs=[]
    for a in (0.,*amplitudes):
        for sign in ([1] if a==0 else [-1,1]):
            x=np.asarray(x0)+sign*a*v; r=refine(o,x,**kw);runs.append(r)
            if r['status']=='saddle' and all(np.linalg.norm(np.array(r['x'])-p)>1e-5 for p in out):out.append(np.array(r['x']))
    return out,runs

def recover(o,x0,amplitudes=(.05,.1,.2,.35),**kw):
    """Local reseeding, first successful saddle only; caller must verify connectivity.
    Use up to two lowest eigenvectors, never reference coordinates. Counts cumulative.
    """
    x0=np.asarray(x0,float);r=refine(o,x0,**kw);runs=[r]
    if r['status']=='saddle':return r,runs
    H=o.dense(x0,kw.get('method')=='fd');_,U=eigh(H);rad=kw.get('maxdist',1.)
    for a in amplitudes:
        if a>=rad:continue
        for v in U[:,:min(2,len(x0))].T:
            for sign in (-1,1):
                options=dict(kw,maxdist=rad-a)
                r=refine(o,x0+sign*a*v,**options);runs.append(r)
                if r['status']=='saddle':return r,runs
    return r,runs

def hv_richardson(o,x,v,h):
    """Central h/h/2 comparison; indicator, not rigorous error bound."""
    old=o.h
    try:
        o.h=h;large=o.hv(x,v);o.h=h/2;small=o.hv(x,v)
    finally:o.h=old
    return (4*small-large)/3, np.linalg.norm(small-large)/3

def local_certificate(g,H,radius,L,gradient_error=0.,hessian_error=0.):
    """Sufficient contraction/inertia certificate, conditional on independently valid bounds.
    ||gtrue-g||<=gradient_error; ||Htrue-H||<=hessian_error at center;
    Hessian Lipschitz constant L on closed ball in fixed vibrational coordinates.
    """
    ev=eigh(H,eigvals_only=True);gap=float(min(abs(ev)))
    if gap<=0:return dict(certified=False,reason='singular_model')
    b=float(np.linalg.norm(np.linalg.solve(H,g))+gradient_error/gap)
    err=hessian_error+L*radius;q=err/gap
    inertia=bool(ev[0]+err<0 and ev[1]-err>0)
    return dict(certified=bool(q<1 and b+q*radius<=radius and inertia),b=b,q=q,inertia=inertia,radius=radius,curvature_margin=gap,displacement_bound=b/(1-q) if q<1 else None)
