"""Local derivative GP in invariant descriptors; conditional holdout gate.
No surrogate value enters the electronic oracle or nuclear certificate.
"""
import numpy as np
from scipy.linalg import cho_factor,cho_solve

def cov(q,r,length,amplitude,descriptor):
    x,J=descriptor(q);y,K=descriptor(r);z=x-y;l2=length**2;k=amplitude*np.exp(-.5*(z@z)/l2);n=len(q);a=np.empty((n+1,n+1));u=J.T@z;v=K.T@z
    a[0,0]=k;a[0,1:]=k*v/l2;a[1:,0]=-k*u/l2;a[1:,1:]=k*(J.T@K/l2-np.outer(u,v)/l2**2)
    return a

def identity(q):return np.asarray(q),np.eye(len(q))

class GP:
    def __init__(self,obs,x,E,g,H,descriptor,length):
        self.obs=obs;self.x=x;self.E=E;self.g=g;self.H=H;self.desc=descriptor;self.l=length;n=len(x);b=n+1
        y=np.concatenate([np.r_[e-E-g@(q-x)-.5*(q-x)@H@(q-x),gg-g-H@(q-x)] for q,e,gg in obs]);self.a=max(1e-12,np.max(abs(y))**2);A=np.empty((len(obs)*b,len(obs)*b))
        for i,(q,*_) in enumerate(obs):
            for j,(r,*_) in enumerate(obs[:i+1]):
                block=cov(q,r,length,self.a,descriptor);A[i*b:(i+1)*b,j*b:(j+1)*b]=block;A[j*b:(j+1)*b,i*b:(i+1)*b]=block.T
        A.flat[::len(A)+1]+=max(1e-14,self.a*1e-9);self.factor=cho_factor(A);self.alpha=cho_solve(self.factor,y)
    def predict(self,q):
        z=q-self.x;K=np.hstack([cov(q,r,self.l,self.a,self.desc) for r,*_ in self.obs]);mu=np.r_[self.E+self.g@z+.5*z@self.H@z,self.g+self.H@z]+K@self.alpha
        var=np.maximum(np.diag(cov(q,q,self.l,self.a,self.desc)-K@cho_solve(self.factor,K.T)),0.)
        return float(mu[0]),mu[1:],np.sqrt(var)

def proposal(obs,x,E,g,H,radius,baseline,descriptor=None):
    desc=descriptor or identity;sel=[]
    # Exclude duplicates, do not train across geometry charts or protocols.
    for q,e,gg in reversed(obs):
        if np.linalg.norm(q-x)<=max(2*radius,.25) and np.linalg.norm(q-x)>1e-8 and all(np.linalg.norm(q-r[0])>1e-8 for r in sel):sel.append((q,e,gg))
        if len(sel)==7:break
    if len(sel)<3 or (len(x)+1)*(len(sel)+1)>640:return None,dict(reason='insufficient_distinct_local_data')
    # Holdout is a prior true evaluation, never used to fit this validation model.
    # Current E,g are fixed prior; criterion is relative to its own prediction.
    test=sel[0];train=[(x,E,g),*sel[1:]];z=test[0]-x;length=max(.03,float(np.linalg.norm(desc(x+baseline)[0]-desc(x)[0])),float(np.median([np.linalg.norm(desc(q)[0]-desc(x)[0]) for q,*_ in train[1:]])))
    try:
        gp=GP(train,x,E,g,H,desc,length);et,gt,st=gp.predict(test[0]);base_err=np.linalg.norm(g+H@z-test[2]);err=np.linalg.norm(gt-test[2]);diag=dict(holdout_error=float(err),prior_error=float(base_err),descriptor='pair_inverse' if descriptor else 'identity',observations=len(train),length=length)
        if err>min(.85*base_err,max(.3*np.linalg.norm(test[2]),1e-7)):return None,dict(diag,reason='holdout_failed')
        gp=GP([*train,test],x,E,g,H,desc,length);q=x+baseline;_,gb,sig=gp.predict(q);initial=np.linalg.norm(gb);best=initial;w,V=np.linalg.eigh(H);inv=(V*(1/np.where(abs(w)>1e-4,w,np.where(w<0,-1e-4,1e-4))))@V.T;steps=0
        for _ in range(8):
            p=-inv@gb;p*=min(1.,.35*radius/max(np.linalg.norm(p),1e-30));t=q+p;t=x+(t-x)*min(1.,radius/max(np.linalg.norm(t-x),1e-30));_,gg,ss=gp.predict(t)
            if np.linalg.norm(gg)>=best or np.linalg.norm(ss[1:])>max(.25*np.linalg.norm(g),1e-7):break
            q,gb,sig=t,gg,ss;best=np.linalg.norm(gg);steps+=1
        ok=steps>0 and best<.8*initial
        return (q-x if ok else None),dict(diag,microsteps=steps,posterior_gradient_sigma=float(np.linalg.norm(sig[1:])),predicted_gradient_norm=float(best),accepted_proposal=bool(ok),predicted_gradient=gb.tolist())
    except (ValueError,np.linalg.LinAlgError,FloatingPointError) as exc:return None,dict(reason='GP_fallback',detail=str(exc))
