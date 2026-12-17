"""Q02.1 opt-in local model algebra. Units bohr, u, Eh. No PES here."""
import numpy as np
from numpy.linalg import norm
from scipy.linalg import solve_triangular
from itertools import combinations
from internals_r22 import RADII,_unit,_dot,_cross
from scipy.special import expit

def unit(x):
    if norm(x)<1.e-13:raise ValueError('undefined direction')
    return x/norm(x)

def sym(B):return (B+B.T)*.5

def tr(B,g,W,radius,C=None):
    """Whiten two SPD forms and solve regularized least squares by SVD."""
    B,g,W=map(lambda x:np.asarray(x,float),(B,g,W))
    n=g.size
    C=np.eye(n) if C is None else np.asarray(C,float)
    if g.shape!=(n,) or not n or not np.isfinite(g).all() or not 0<radius<np.inf:
        raise ValueError('invalid gradient or radius')
    for A in (B,W,C):
        if A.shape!=(n,n) or not np.isfinite(A).all():raise ValueError('invalid shape/data')
    for A in (W,C):
        if norm(A-A.T)>1e-12*norm(A):raise ValueError('nonsymmetric metric')
    L=np.linalg.cholesky(W);R=np.linalg.cholesky(C).T
    A=solve_triangular(L,(R@B).T,lower=True).T
    U,s,Vt=np.linalg.svd(A,full_matrices=False)
    rhs=U.T@(R@g)
    cut=n*np.finfo(float).eps*s[0]
    z=-Vt.T@np.divide(rhs,s,where=s>cut,out=np.zeros_like(s))
    mu=0.
    if norm(z)>radius:
        lo=0.;hi=norm(s*rhs)/radius
        if hi<=0 or not np.isfinite(hi):raise FloatingPointError('undefined secular bracket')
        for _ in range(160):
            m=(lo+hi)/2
            if m==lo or m==hi:break
            if norm((s*rhs)/(s*s+m))>radius:lo=m
            else:hi=m
        mu=hi;z=-Vt.T@((s*rhs)/(s*s+mu))
    p=solve_triangular(L.T,z)
    bp=B@p;force=B.T@(C@(g+bp))+mu*(W@p)
    kkt=norm(force)/max(1.,norm(B.T@(C@g)),norm(B.T@(C@bp)),mu*norm(W@p))
    size=float(np.sqrt(p@W@p))
    comp=abs(mu*(size-radius)*(size+radius))/max(1.,mu*radius**2)
    if not (kkt<=1e-10 and comp<=1e-10 and size<=radius*(1+1e-12)):
        raise FloatingPointError('unresolved trust region')
    return p,dict(kkt=kkt,mu=mu,complementarity=comp,size=size,smin=s[-1],smax=s[0],
                  rank=int(sum(s>cut)),condition=s[0]/s[-1] if s[-1]>cut else None)

def complement(v):
    return np.linalg.qr(unit(v)[:,None],mode='complete')[0][:,1:]

def schur(B,g,v,ctol=1.e-6):
    """Coupled transverse elimination. No regularization of negative curvature."""
    v=unit(np.asarray(v,float));U=complement(v)
    K=sym(U.T@B@U);c=U.T@B@v
    if K.size and np.linalg.eigvalsh(K)[0]<=ctol:raise ValueError('unstable transverse model')
    b,z=np.linalg.solve(K,np.column_stack((U.T@g,c))).T
    alpha=float(v@B@v-c@z)
    if alpha>=-ctol:raise ValueError('unresolved reduced curvature')
    dt=-(v@g-c@b)/alpha
    return dt*v-U@(b+dt*z),dict(alpha=alpha,coupling=norm(c),transverse=norm(b),dt=dt)

def follow(B,previous,prior=None,gap=1.e-4):
    w,V=np.linalg.eigh(B)
    # Follow the lowest block, not a chemically convenient positive mode.
    mask=w-w[0]<=gap;P=V[:,mask]@V[:,mask].T
    u=P@unit(previous)
    if prior is not None:
        a=P@unit(prior);u+=a*(.5 if a@u>=0 else -.5)
    v=unit(u) if norm(u)>1.e-10 else V[:,0]
    lam=v@B@v
    return v,dict(rayleigh=lam,ritz=norm(B@v-lam*v),block=int(sum(mask)),
                  gap=min(w[~mask]-w[0],default=None),overlap=abs(v@unit(previous)),
                  chemical=abs(v@unit(prior)) if prior is not None else None)

class Wilson:
    """Fixed local graph. Reference scales are constants during differentiation."""
    def __init__(self,x,elements,edges=()):
        self.neighbors=[[] for _ in x];self.elements=tuple(elements);self.pairs=[]
        for i,j in combinations(range(len(x)),2):
            r=norm(x[i]-x[j])
            l=RADII[elements[i]]+RADII[elements[j]]
            bond=r<1.28*l or (i,j) in edges or (j,i) in edges
            if bond:
                self.neighbors[i].append(j);self.neighbors[j].append(i)
            self.pairs.append((i,j,r,1. if bond else .025*expit((1.6*l-r)/.6),bond))
        self.length={(i,j):r for i,j,r,_,_ in self.pairs}
        self.linear={}
        for j,adj in enumerate(self.neighbors):
            for i,k in combinations(adj,2):
                a=unit(x[i]-x[j]);b=unit(x[k]-x[j])
                if norm(np.cross(a,b))<.05:
                    sign=1 if a@b>=0 else -1
                    self.linear[i,j,k]=sign,complement(a)

    def rows(self,x,Q):
        D=Q.reshape(len(x),3,-1);cols=[];labels=[];weights=[];values=[];uv={}
        def add(label,v,J,w,l=1.):
            cols.append(J*l);values.append(v*l);labels.append(label);weights.append(w)
        for i,j,r,w,bond in self.pairs:
            a=x[j]-x[i];d=D[j]-D[i]
            if norm(a)<.15:raise ValueError('short pair')
            u,U=_unit(a,d);uv[i,j]=u,U;uv[j,i]=-u,-U
            add(('bond' if bond else 'contact',i,j),norm(a),u@d,w)
        def scale(i,j):return self.length[min(i,j),max(i,j)]
        for j,adj in enumerate(self.neighbors):
            for i,k in combinations(adj,2):
                a,A=uv[j,i];b,B=uv[j,k]
                l=np.sqrt(scale(i,j)*scale(j,k))
                if (i,j,k) in self.linear:
                    sign,F=self.linear[i,j,k]
                    for h,v in enumerate(F.T):
                        add(('bend',i,j,k,h),v@(a-sign*b),v@(A-sign*B),.18,l)
                else:
                    c,J=_dot(a,A,b,B);sin=norm(np.cross(a,b))
                    if sin<1.e-5:raise ValueError('angle rank change')
                    add(('angle',i,j,k),np.arctan2(sin,c),-J/sin,.18,l)
        for j,k,r,_,bond in self.pairs:
            if not bond:continue
            b,B=uv[j,k]
            for i in self.neighbors[j]:
                if i==k:continue
                a,A=uv[j,i];p,P=_cross(a,A,b,B)
                for t in self.neighbors[k]:
                    if t in (i,j):continue
                    c,C=uv[k,t];q,T=_cross(b,B,c,C)
                    if min(norm(p),norm(q))<.05:continue
                    e,E=_unit(p,P);f,F=_unit(q,T)
                    z,Z=_cross(e,E,f,F)
                    for name,(value,J) in [('cos',_dot(e,E,f,F)),('sin',_dot(b,B,z,Z))]:
                        add((name,i,j,k,t),value,J,.012,r)
        return np.array(values),np.vstack(cols),np.array(weights),labels

def metric(B,rows=None,beta=.5):
    if not 0<=beta<=1:raise ValueError('invalid metric weight')
    d=len(B)
    def clip(H):
        l,V=np.linalg.eigh(sym(H))
        return sym((V*np.clip(l,.1,10.))@V.T)
    w,V=np.linalg.eigh(B)
    a=np.maximum(abs(w),1.e-5)
    S=clip((V*np.sqrt(a/np.median(a)))@V.T)
    C=np.eye(d);rank=0
    if rows is not None:
        _,J,k,_=rows
        A=J.T@(k[:,None]*J)
        rank=np.linalg.matrix_rank(J,tol=1e-9)
        C=clip(A/max(np.trace(A)/d,1e-12))
    W=clip(beta*S+(1-beta)*C)
    return W,dict(rank=int(rank),spectrum=np.linalg.eigvalsh(W),beta=beta)

def profile(eg,x,B,v,span=.35,tol=1e-7,cap=.18,domain=None):
    """Bounded continuation for a linear reaction coordinate. Seeds only."""
    from optts_r314 import bofill
    v=unit(v);U=complement(v);rows=[]
    def station(s,origin):
        y,H=origin
        delta=v*(s-v@(y-x))
        if norm(delta)>cap:return None
        q=y+delta
        if domain is not None and not domain(q):return None
        E,g=eg(q)
        for i in range(10):
            K=sym(U.T@H@U)
            row=dict(s=s,q=q.copy(),E=E,multiplier=v@g,residual=norm(U.T@g),
                     constraint=abs(v@(q-x)-s),minimum_K=min(np.linalg.eigvalsh(K),default=None))
            rows.append(row)
            if K.size and row['minimum_K']<=1.e-6:return None
            if row['residual']<=tol and row['constraint']<1.e-10:return q,H,float(v@g)
            p=-U@np.linalg.solve(K,U.T@g);p*=min(1.,cap/norm(p))
            for _ in range(6):
                if domain is None or domain(q+p):
                    e,h=eg(q+p)
                    if norm(U.T@h)<norm(U.T@g):break
                p*=.5
            else:return None
            H=bofill(H,p,h-g)
            q,E,g=q+p,e,h
        return None
    c=station(0.,(x,B))
    if c is None:return None,rows,'unstable_or_unrelaxed'
    if abs(c[2])<=tol:return c[0],rows,'center_seed'
    direction=np.sign(c[2]);left=0.;a=c
    for k in range(1,6):
        right=direction*span*k/5
        b=station(right,a[:2])
        if b is None:return None,rows,'unstable_or_unrelaxed'
        if direction*b[2]<=0:break
        left,a=right,b
    else:return None,rows,'no_maximum_bracket'
    for _ in range(12):
        if abs(b[2])<=tol:return b[0],rows,'profile_seed'
        t=np.clip(a[2]/(a[2]-b[2]),.1,.9)
        m=left+t*(right-left)
        c=station(m,(a if t<.5 else b)[:2])
        if c is None:return None,rows,'lost_branch'
        if direction*c[2]>0:left,a=m,c
        else:right,b=m,c
        if abs(c[2])<=tol:return c[0],rows,'profile_seed'
    return None,rows,'unresolved_multiplier'


def search(eg,x,B,*,variant='A',radius=.08,maxiter=60,gtol=1.e-7,beta=.5,
           axis=None,rows=None,limit=None,stationary=None,domain=None,log=None,shared_newton=False):
    """Chart-local seed generator. Results must pass an independent classifier."""
    from optts_r314 import bofill
    if variant not in ('A','AB','ABC'):raise ValueError('unknown policy')
    trace=[] if log is None else log
    x=np.array(x,float);B=sym(B);E,g=eg(x)
    w,V=np.linalg.eigh(B);previous=V[:,0] if axis is None else unit(axis)
    rad=radius;reject=0;best=(norm(g),x.copy());status='iteration_limit'
    used=False
    for it in range(maxiter+1):
        if (stationary(x) if stationary else norm(g)<=gtol):
            status='candidate';break
        if it>=maxiter:break
        eig=np.linalg.eigvalsh(B)
        v,mode=follow(B,previous,axis)
        W,md=metric(B,rows(x) if rows else None,beta)
        entry=dict(iteration=it,x=x.copy(),mode_vector=v,gradient_q=g,radius=rad,metric=md,mode=mode,gradient=norm(g),
                   eigenvalues=eig,model_index=int(sum(eig< -1e-6)),E=E,accepted=False)
        trace.append(entry)
        if reject>=2 and variant=='ABC' and not used:
            used=True
            z,probe,why=profile(eg,x,B,v,span=min(.5,5*radius),tol=gtol*.25,
                               cap=min(.18,1.5*radius),domain=domain)
            entry.update(profile=probe,reason=why)
            if z is None:status=why;break
            x=z;E,g=eg(x);reject=0
            entry.update(accepted=True,stage='profile_seed')
            if norm(g)<best[0]:best=norm(g),x.copy()
            continue
        p,diag=tr(B,g,W,rad);entry['TR']=diag
        if variant!='A':
            try:
                step,info=schur(B,g,v)
                # Conditional minimizer of transverse block along the relaxed line.
                U=complement(v);K=U.T@B@U
                z=-U@np.linalg.solve(K,U.T@g)
                if step@W@step>rad**2 and z@W@z<rad**2:
                    a=step-z;aa=a@W@a;bb=z@W@a
                    step=z+a*((np.sqrt(bb*bb+aa*(rad**2-z@W@z))-bb)/aa)
                info['selected']=bool(step@W@step<=rad**2*(1+1e-12) and
                     norm(g+B@step)<=norm(g+B@p)*1.05+1e-13 and reject==0)
                if info['selected']:p=step
                entry['schur']=info
            except ValueError as e:entry['schur']=str(e)
        # On a full rank interior step the metric and elimination leave
        # Newton unchanged. Use identical arithmetic for paired exact keys.
        if shared_newton and diag['mu']==0 and diag['rank']==len(g) and entry['model_index']==1:
            from optts_r314 import spectral_step
            t,shift=spectral_step(*np.linalg.eigh(B),g,rad)
            if not shift and norm(t-p)<1e-10 and norm(g+B@t)<1e-11 and t@W@t<=rad**2:
                entry['common_interior']=True;p=t
        if limit is not None:p=limit(x,p)
        pred=.5*(g@g-(g+B@p)@(g+B@p))
        entry.update(step=p.copy(),pred=pred,size=norm(p),size_W=np.sqrt(p@W@p))
        if pred<=64*np.finfo(float).eps*max(1.e-16,g@g) or norm(p)<1.e-10:
            status='null_or_unresolved';entry['reason']=status;break
        if domain is not None and not domain(x+p):
            entry['reason']='domain';rad*=.4;reject+=1;continue
        en,gn=eg(x+p)
        act=.5*(g@g-gn@gn);rho=act/pred
        if variant!='A' and rho<=.1 and eig[0]<-1e-6 and len(eig)>1 and eig[1]>1e-6:
            # Hold soft amplitudes, equilibrate stiff components, at most two
            # residual evaluations. Same W and same projected predictor.
            U=np.linalg.eigh(B)[1][:,eig>max(.01,4*abs(eig[0]))]
            K=U.T@B@U
            corrected=[]
            for _ in range(2):
                if not U.size or norm(U.T@gn)<.25*norm(g):break
                z=p-U@np.linalg.solve(K,U.T@gn)
                z*=min(1.,rad/max(1.e-30,np.sqrt(z@W@z)))
                if limit is not None:z=limit(x,z)
                if norm(z-p)>.3*norm(p) or (domain and not domain(x+z)):break
                # The predictor includes the measured residual of the relaxed
                # block. Soft component remains the original linear prediction.
                r=gn-g-B@p
                m=g+B@z+U@(U.T@r)
                pr=.5*(g@g-m@m)
                if pr<max(.25*entry['pred'],1e-20):break
                corrected.append(dict(p=p.copy(),E=en,g=gn.copy(),pred=pred,act=act))
                p=z;en,gn=eg(x+p);pred=pr;act=.5*(g@g-gn@gn);rho=act/pr
                if rho>.1:break
            if corrected:
                entry.update(transverse=corrected,step=p.copy(),pred=pred,size=norm(p),size_W=np.sqrt(p@W@p))
        defect=gn-g-B@p
        err=norm(defect)/max(norm(gn-g),norm(B@p),1.e-14)
        entry.update(defect_absolute=norm(defect),trial_gradient=norm(gn),trial_energy=en,actual=act,rho=rho,defect=err,
                     y=gn-g,accepted=bool(rho>.1),soft_fraction=norm(p)/rad)
        if rho>.1:
            B=bofill(B,p,gn-g);entry['secant_residual']=norm(B@p-(gn-g))
            previous=v;x=x+p;E,g=en,gn;reject=0
            if norm(g)<best[0]:best=(norm(g),x.copy())
            if rho>.75 and entry['size_W']>.7*rad:rad=min(1.6*rad,.8)
            elif rho<.25:rad*=.65
            entry['reason']='accepted'
        else:
            entry['reason']='model_defect' if err>.6 else 'merit_veto'
            rad*=.4;reject+=1
        if rad<1.e-7 or reject>=5:status='stalled';break
    return dict(x=x,E=E,g=norm(g),B=B,best=best,status=status,history=trace)
