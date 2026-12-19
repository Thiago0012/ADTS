"""Experimental regularized, local symmetric secant reconstruction for OPTTS.
Only models live here. No classification by a reconstructed eigenvalue.
"""
from dataclasses import dataclass,field
import numpy as np
from numpy.linalg import norm,eigh
from optts_r314 import spectral_step,unit,tracked_mode,GeometryDomainRejected
from advanced import controlled

def sym(B):
    return .5*(B+B.T)

def fit(P,U,Y,weight,reg=1.e-4):
    """Symmetric ridge fit on numerically independent right directions.
    Columns of U are unit vectors and columns of Y are directional derivatives.
    The untouched complementary block remains equal to the prior.
    """
    if reg<=0 or not np.isfinite(reg) or not np.all(np.asarray(weight)>0):
        raise ValueError('invalid precision')
    W=np.sqrt(weight)
    A=U*W
    R=(Y-P@U)*W
    V,s,T=np.linalg.svd(A,full_matrices=False)
    active=s>max(s[0]*1e-6,1e-10)
    V,s,T=V[:,active],s[active],T[active]
    if not len(s):return P.copy(),dict(rank=0,defect=1.)
    C=(R@T.T)*s
    D=V.T@C
    lam=s*s
    K=(D+D.T)/(lam[:,None]+lam[None,:]+2*reg)
    L=(C-V@D)/(lam+2*reg)
    Z=L+.5*V@K
    H=sym(P+Z@V.T+V@Z.T)
    return H,dict(rank=len(s),condition=float(s[0]/s[-1]),gain=norm(H-P),
                  defect=norm((H@U-Y)*W)/max(1e-15,norm(Y*W)))

@dataclass
class State:
    anchor:np.ndarray
    P:np.ndarray
    pairs:list=field(default_factory=list)
    noise:float=1e-9
    rough:float=.05
    age:float=0.
    def add(self,x,p,dy,probe=False):
        length=norm(p)
        if length<=1e-10 or norm(dy)<=4*self.noise:return
        self.pairs.append((x.copy(),p/length,dy/length,length,probe))
        self.pairs=self.pairs[-min(12,len(p)+3):]
    def matrix(self,x,mode):
        if mode=='no_memory' or not self.pairs:return self.P,dict(rank=0)
        cols=[];targets=[];weights=[]
        for z,u,y,length,probe in self.pairs:
            d=norm(x-z)
            if d>.65:continue
            err=2*self.noise/length+self.rough*(d+length*(.05 if probe else .25))+1e-7
            cols.append(u);targets.append(y);weights.append(1./err**2)
        if not cols:return self.P,dict(rank=0)
        w=np.array(weights)
        w/=max(w.max(),1.)
        return fit(self.P,np.column_stack(cols),np.column_stack(targets),w)
    def move(self,z,D):
        """Rebase in the polar isometry, drop all data on rank loss."""
        if D.shape!=self.P.shape or not np.isfinite(D).all():return None,None,[]
        U,s,V=np.linalg.svd(D,full_matrices=False)
        if min(s)<=.95 or max(s)>1+1.e-8:return None,None,s
        T=U@V
        B,_=self.matrix(z,'full')
        out=State(np.zeros_like(z),sym(T@B@T.T),noise=self.noise,
                  rough=self.rough,age=self.age+norm(self.anchor-z)+norm(1-s))
        for a,u,y,l,b in self.pairs:
            if norm(a-z)<.35 and norm((D-T)@u)<.01:
                out.pairs.append((T@(a-z),T@u,T@y,l,b))
        return out,T,s

def initial(o,z,g,h,eta,central):
    n=len(z)
    t=h if central else np.clip(np.sqrt(4*eta/.1),h/30,h/3)
    def col(d):
        a=controlled(o,z+d)[1]
        b=controlled(o,z-d)[1] if central else g
        return (a-b)/((2 if central else 1)*t)
    A=np.column_stack([col(d) for d in t*np.eye(n)])
    return State(z.copy(),sym(A),noise=eta),dict(h=t,asymmetry=norm(A-A.T,2))

def probe(o,z,u,h,E):
    em,gm=controlled(o,z-h*u)
    ep,gp=controlled(o,z+h*u)
    return (gp-gm)/(2*h),(em-E+ep-E)/h**2

def solve(o,z,log,verify,*,axis=None,state=None,mode='full',gtol=1e-5,
          ctol=1e-6,h=.003,eta=1.e-9,limit=lambda p:p,maxiter=36,
          chart_radius=np.inf,ready=None):
    """One affine epoch. Rejected E/g contribute secants, never new centers."""
    z=np.asarray(z,float).copy();rad=.20;v=axis;repairs=0;reject=0
    last=None;floor_grad=4*eta
    def note(action,**kw):log.append(dict(action=action,calls=o.calls,**kw))
    def finish(status):return dict(status=status,z=z,state=state,v=v)
    E,g=controlled(o,z)
    for k in range(maxiter):
        resolved=True
        if state is not None and floor_grad<norm(g)<=gtol:
            D,_=state.matrix(z,mode)
            lam,W=eigh(D)
            shift=norm((W.T@g)/np.maximum(abs(lam),ctol))
            resolved=shift<=.00025 or norm(g)<max(10*eta,1.e-8)
        if resolved and norm(g)<=gtol and (ready is None or ready(z)):
            c=verify(z)
            note('certificate',kind=c['kind'],gnorm=norm(g))
            if c['kind']=='index1':return finish('index1')
            if c['kind'] not in ('higher_index','minimum'):return finish('unresolved')
            if 'projected_hessian' in c and ready is None:
                state=State(z.copy(),np.array(c['projected_hessian']),noise=eta)
        if state is None:
            state,details=initial(o,z,g,h,eta,mode=='central')
            note('matrix',**details)
        B,details=state.matrix(z,mode)
        w,V=eigh(B)
        v=V[:,0] if v is None else tracked_mode(w,V,v,ctol)[0]
        idx=int(sum(w < -ctol));j=np.argmin(abs(w))
        soft=abs(w[j])<=max(ctol,4*eta/h)
        # An apparent change in inertia in a shallow trough may be caused
        # by old secants. Verify the extra negative direction before escape.
        extra=(idx>1 and abs(w[1])<.01 and norm(g)>gtol and k>0)
        need=soft or extra or reject>=2 or rad<.002 or state.age>.8
        if mode!='no_probe' and need and repairs<3:
            u=V[:,j] if soft or last is None else unit(last)
            if extra:
                u=V[:,np.argmin(abs(V[:,:idx].T@v))]
            a,k1=probe(o,z,u,h,E)
            b,k2=probe(o,z,u,h/2,E)
            y=(4*b-a)/3
            noise=128*np.finfo(float).eps*max(1.,abs(E))/h**2
            err=norm(b-a)/3+4*eta/h
            note('probe',cause='soft' if soft else 'secant_or_age',u=u,
                 mismatch=norm(B@u-y),error=err,d2=abs(u@y-k2),ritz=norm(y-u*(u@y)))
            if abs(u@y-k2)>max(5.e-5,8*err+noise):return finish('inconsistent_curvature')
            if soft and norm(y)<=ctol+err and abs(g@u)>gtol:return finish('unrepresented_gradient')
            # Promote only the measured column. Reset stale conflicting secants.
            state.P=fit(B,u[:,None],y[:,None],np.ones(1),1e-9)[0]
            state.pairs=[];state.anchor=z.copy();state.age=0.
            state.add(z,h*u,h*y,True)
            repairs+=1;reject=0;rad=max(rad,.04);last=None
            continue
        if resolved and norm(g)<=gtol and idx!=1:
            # Wrong stationary index. A direction orthogonal to the followed
            # eigenvector is selected in the negative eigenspace.
            if idx>1:
                Q=V[:,:idx];C=Q.T@v
                u=Q@eigh(np.eye(idx)-np.outer(C,C))[1][:,-1]
                sign=1
            elif idx==0:
                u=v;sign=-1
            else:return finish('unresolved')
            choices=[]
            for sense in (-1,1):
                p=limit(.18*sense*u)
                try:e1,g1=controlled(o,z+p)
                except GeometryDomainRejected:continue
                state.add(z+p/2,p,g1-g)
                if sign*(e1-E)<0:choices.append((norm(g1),p,e1,g1))
            note('escape',index=idx,valid=len(choices))
            if not choices:return finish('no_escape')
            _,p,E,g=min(choices,key=lambda t:t[0]);z=z+p
            if norm(z)>=chart_radius:return finish('rebase')
            continue
        p,mu=spectral_step(w,V,g,rad,None if idx==1 else v)
        p=limit(p);length=norm(p)
        pred=.5*(g@g-norm(g+B@p)**2)
        if length<1e-12 or (idx==1 and pred<=floor_grad*norm(g)):
            if repairs>=3 or mode=='no_probe':return finish('noise_or_nullspace')
            reject=2;last=g;continue
        try:e1,g1=controlled(o,z+p)
        except GeometryDomainRejected as err:
            note('domain',reason=str(err),radius=rad)
            rad*=.4;reject+=1
            if reject>=5:return finish('domain')
            continue
        # Newton correction in the spectrally stiff normal space. The first
        # failed predictor measures the nonlinear residual of the displacement.
        corrected=False
        if idx==1 and mode!='no_normal' and norm(g1)>.85*norm(g):
            slow=norm(B@p)/length
            stiff=np.abs(w)>max(8*slow,1.e-4)
            if stiff.any():
                U=V[:,stiff]
                d=-U@((U.T@g1)/w[stiff])
                if 1e-8<norm(d)<.25*length and norm(limit(p+d)-p-d)<1e-10:
                    norm_p=norm(p+d)
                    if norm_p<=rad*1.04:
                        try:
                            e2,g2=controlled(o,z+p+d)
                            note('normal',error_before=norm(g1),error_after=norm(g2),delta=norm(d))
                            if mode!='accepted_only':state.add(z+p+d/2,d,g2-g1)
                            if norm(g2)<norm(g1):
                                e1,g1=e2,g2
                                p=p+d;length=norm_p;corrected=True
                        except GeometryDomainRejected:pass
        dy=g1-g;defect=dy-B@p
        actual=.5*(g@g-g1@g1)
        noise_margin=eta*(norm(g)+norm(g1))+eta**2
        rho=actual/pred if pred>noise_margin else None
        signed=E+g@p+.5*p@B@p-e1
        error=norm(defect)
        # Reflected descent in a basin of incorrect inertia is not LS descent.
        refl=g-2*v*(g@v)
        work=E-e1+(p@v)*(v@(g+g1))
        linear=-refl@p
        switched=(idx!=1 and linear>eta*length and work>.1*linear
                  and -(refl+(dy-2*v*(v@dy)))@p>=-.5*linear)
        ok=(idx==1 and rho is not None and rho>.1 and actual>noise_margin) or switched
        note('trial',iteration=k,radius=rad,idx=idx,gnorm=norm(g),pred=pred,rho=rho,
             error=error,energy_error=signed,reflected_work=work,corrected=corrected,margin=noise_margin,accepted=bool(ok),
             step=length,mu=mu,reflect=bool(switched),min_abs=abs(w[j]),**details)
        if ok or mode!='accepted_only':
            state.add(z+p/2,p,dy)
        if mode=='no_memory' and ok:
            from optts_r314 import bofill
            state.P=bofill(B,p,dy)
        if length>.01:
            state.rough=float(np.clip(.8*state.rough+.2*error/length**2,1.e-4,10))
        if error>1.e-12:last=defect
        if ok:
            z=z+p;E,g=e1,g1;reject=0
            if switched or corrected or error<.3*max(norm(dy),floor_grad):rad=min(.20,1.6*rad)
            elif error>.7*norm(dy):rad=max(.002,rad*.55)
            if norm(z)>=chart_radius:return finish('rebase')
        else:
            reject+=1
            rad*=.4
            if reject>=5 or rad<1e-6:return finish('trust_collapse')
    return finish('iteration_limit')
