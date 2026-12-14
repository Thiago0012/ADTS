"""Native orbital trust-region minimization and matrix-free electronic stability.
All Fock evaluations use the same energy model, basis, grid and solvent.
Real orbital rotations; finite-difference Fock response, not analytical CPKS.
"""
import numpy as np
from scipy.linalg import eigh, expm
from scipy.sparse.linalg import LinearOperator, eigsh, ArpackNoConvergence

class Chart:
    def __init__(self,S,X,F,P,occ,restricted):
        self.S=S;self.occ=tuple(occ);self.restricted=restricted
        # natural occupied/virtual subspaces preserve the current idempotent density
        self.C=[]
        for p in P:
            _,u=eigh(X.T@S@p@S@X);self.C.append(X@u[:,::-1])
        self.C=np.array(self.C);self.ids=(0,) if restricted else (0,1)
        self.shapes=[(len(S)-occ[k],occ[k]) for k in self.ids]
        self.sizes=[a*b for a,b in self.shapes];self.n=sum(self.sizes)
        self.F=F;self.P=P
    def blocks(self,v):
        j=0
        for k,shape,size in zip(self.ids,self.shapes,self.sizes):
            yield k,v[j:j+size].reshape(shape);j+=size
    def rotate(self,v):
        C=self.C.copy()
        for k,t in self.blocks(v):
            n=self.occ[k];A=np.zeros((C.shape[1],)*2);A[n:,:n]=t;A[:n,n:]=-t.T;C[k]=C[k]@expm(A)
        if self.restricted:C[1]=C[0]
        return C,np.array([c[:,:n]@c[:,:n].T for c,n in zip(C,self.occ)])
    def grad(self,F,C=None):
        C=self.C if C is None else C
        return np.concatenate([(2*(C[k,:,n:].T@(F[0]+F[1] if self.restricted else F[k])@C[k,:,:n])).ravel() for k in self.ids for n in (self.occ[k],)])
    def hv(self,v,fock,step=2e-4):
        # Pull back orbital gradients with transported frame; at stationary point exact Hessian limit.
        norm=np.linalg.norm(v)
        if norm==0:return np.zeros_like(v)
        h=step/norm;cp,pp=self.rotate(h*v);cm,pm=self.rotate(-h*v)
        fp,_,_=fock(pp);fm,_,_=fock(pm)
        return (self.grad(fp,cp)-self.grad(fm,cm))/(2*h)
    def precond(self):
        vals=[]
        for k in self.ids:
            n=self.occ[k];f=self.C[k].T@(self.F[0]+self.F[1] if self.restricted else self.F[k])@self.C[k];d=np.diag(f);vals.extend(np.maximum(2*(d[n:,None]-d[None,:n]),.05).ravel())
        return np.asarray(vals)

def boundary(s,d,radius):
    a=d@d;b=2*s@d;c=s@s-radius**2
    return (-b+np.sqrt(max(0.,b*b-4*a*c)))/(2*a)

def trust_step(chart,fock,g,radius,maxcg=12):
    """Preconditioned Steihaug CG; negative curvature goes to trust boundary."""
    s=np.zeros_like(g);r=g.copy();z=r/chart.precond();d=-z;rz=r@z
    for i in range(min(maxcg,len(g))):
        hd=chart.hv(d,fock);curv=d@hd
        if curv<=1e-12*(d@d):return s+boundary(s,d,radius)*d,i+1,'negative_curvature'
        a=rz/curv
        if np.linalg.norm(s+a*d)>=radius:return s+boundary(s,d,radius)*d,i+1,'boundary'
        s+=a*d;r+=a*hd
        if np.linalg.norm(r)<=max(1e-10,min(.25,np.sqrt(np.linalg.norm(g)))*np.linalg.norm(g)):return s,i+1,'converged_cg'
        z=r/chart.precond();new=r@z;d=-z+(new/rz)*d;rz=new
    return s,i+1,'cg_limit'

def minimize(P,S,X,occ,fock,restricted,emit,maxsteps=40,max_fock=160):
    """Energy-accepted trust-region steps; no unphysical density mixing or shifted energy."""
    class Limit(Exception):pass
    raw_fock=fock;calls=0
    def fock(p):
        nonlocal calls
        if calls>=max_fock:raise Limit
        calls+=1;return raw_fock(p)
    radius=.15;F,E,ni=fock(P);history=[]
    for it in range(maxsteps):
        ch=Chart(S,X,F,P,occ,restricted);g=ch.grad(F)
        if not ch.n or np.linalg.norm(g)<1e-9:return P,history
        try:
            step,cg,why=trust_step(ch,fock,g,radius);pred=-g@step-.5*step@ch.hv(step,fock)
            if pred<=0 or not np.isfinite(pred):
                step=-g/chart_precond(ch);step*=min(1,radius/max(np.linalg.norm(step),1e-30));pred=-g@step-.5*step@ch.hv(step,fock)
            _,trial=ch.rotate(step);ft,et,nt=fock(trial);actual=E-et;ratio=actual/pred if pred>0 else -np.inf
        except Limit:
            emit("SCF_TRUST_BUDGET",fock_calls=calls,limit=max_fock);break
        accept=bool(actual>0 and ratio>.1)
        record=dict(step=it+1,energy=float(E),orbital_gradient=float(np.linalg.norm(g)),radius=radius,ratio=float(ratio) if np.isfinite(ratio) else None,accepted=accept,cg=cg,reason=why,fock_calls=calls);history.append(record);emit('SCF_TRUST_STEP',**record)
        if ratio<.25:radius*=.25
        elif ratio>.75 and np.linalg.norm(step)>.9*radius:radius=min(.5,2*radius)
        if accept:P,F,E,ni=trial,ft,et,nt
        if radius<1e-7:break
        # energy differences become roundoff-limited close to convergence; use stationarity polishing by SCF.
        if np.linalg.norm(Chart(S,X,F,P,occ,restricted).grad(F))<1e-8:break
    return P,history

def chart_precond(ch):return ch.precond()

def stability(P,S,X,F,occ,fock,restricted,roots=3,max_fock=180):
    class Limit(Exception):pass
    raw_fock=fock;calls=0
    def fock(p):
        nonlocal calls
        if calls>=max_fock:raise Limit
        calls+=1;return raw_fock(p)
    ch=Chart(S,X,F,P,occ,restricted);n=ch.n
    if not n:return dict(status='NO_ROTATIONS',dimension=0)
    # full orbital window, deterministic initial vector, numerical residual and step check
    def solve(h):
        if n<=48:
            H=np.column_stack([ch.hv(v,fock,h) for v in np.eye(n)]);asym=float(np.max(abs(H-H.T)));w,V=eigh((H+H.T)/2);return w[:roots],V[:,:roots],asym
        op=LinearOperator((n,n),matvec=lambda v:ch.hv(v,fock,h),dtype=float)
        w,V=eigsh(op,k=min(roots,n-1),which='SA',tol=1e-6,maxiter=100,v0=np.random.default_rng(17).normal(size=n));ix=np.argsort(w);return w[ix],V[:,ix],None
    try:
        w,V,asym=solve(2e-4);res=[float(np.linalg.norm(ch.hv(v,fock,1e-4)-l*v)) for l,v in zip(w,V.T)]
    except (ArpackNoConvergence,Limit):return dict(status='INCONCLUSIVE',dimension=n,reason='Krylov eigensolver or stability Fock budget not converged',fock_calls=calls)
    eps=max(1e-5,5*max(res),5*(asym or 0));status='UNSTABLE' if w[0]<-eps else ('LOCALLY_STABLE_TESTED_SPACE' if n<=48 else 'NO_NEGATIVE_MODE_FOUND') if w[0]>eps and max(res)<1e-5 else 'INCONCLUSIVE'
    return dict(status=status,dimension=n,space='restricted_real' if restricted else 'independent_real_spin',lowest_Eh=w.tolist(),residuals=res,asymmetry=asym,classification_threshold_Eh=eps,fock_calls=calls)
