"""Bounded, local gradient-enhanced Gaussian process (experimental).
Squared-exponential kernel in a fixed chart, residual from a quadratic prior.
Posterior variance is a model diagnostic, not a certified error bound.
"""
import numpy as np
from scipy.linalg import cho_factor,cho_solve


def cov(x,y,length,amplitude):
    r=np.asarray(x)-np.asarray(y);n=len(r);l2=length**2;k=amplitude*np.exp(-.5*(r@r)/l2);a=np.empty((n+1,n+1));a[0,0]=k;a[0,1:]=k*r/l2;a[1:,0]=-k*r/l2;a[1:,1:]=k*(np.eye(n)/l2-np.outer(r,r)/l2**2);return a

class LocalGP:
    def __init__(self,obs,x,E,g,H,length,noise=1e-9):
        self.x=np.array(x);self.E=float(E);self.g=np.asarray(g);self.H=np.asarray(H);self.l=float(length);self.n=len(x);self.obs=obs
        rows=[]
        for q,e,gg in obs:
            z=q-self.x;rows.extend([e-self.E-self.g@z-.5*z@self.H@z,*(gg-self.g-self.H@z)])
        y=np.asarray(rows);self.a=max(1e-12,float(np.max(abs(y)))**2*max(1.,length**2));N=len(obs);b=self.n+1;K=np.empty((N*b,N*b))
        for i,(q,_,_) in enumerate(obs):
            for j,(r,_,_) in enumerate(obs[:i+1]):
                block=cov(q,r,self.l,self.a);K[i*b:(i+1)*b,j*b:(j+1)*b]=block;K[j*b:(j+1)*b,i*b:(i+1)*b]=block.T
        # Energy and gradient noise are independent, fixed documented regularization.
        K.flat[::len(K)+1]+=np.tile([max(noise**2,self.a*1e-10),*([max(noise**2,self.a/self.l**2*1e-10)]*self.n)],N)
        self.fac=cho_factor(K,check_finite=True);self.alpha=cho_solve(self.fac,y)
    def predict(self,q):
        q=np.asarray(q);z=q-self.x;k=np.hstack([cov(q,r,self.l,self.a) for r,_,_ in self.obs]);prior=np.r_[self.E+self.g@z+.5*z@self.H@z,self.g+self.H@z];mu=prior+k@self.alpha;var=np.maximum(np.diag(cov(q,q,self.l,self.a)-k@cho_solve(self.fac,k.T)),0);return float(mu[0]),mu[1:],np.sqrt(var)


def proposal(obs,x,E,g,H,radius,baseline):
    # Bounded training size, no cross-protocol/geometry chart reuse.
    sel=[]
    for q,e,gg in sorted(obs,key=lambda t:np.linalg.norm(t[0]-x)):
        if np.linalg.norm(q-x)<=max(2*radius,.25) and all(np.linalg.norm(q-r[0])>1e-9 for r in sel):sel.append((q,e,gg))
        if len(sel)==8:break
    if len(sel)<3 or (len(x)+1)*len(sel)>640:return None,dict(reason='insufficient_local_observations_or_size_limit')
    try:
        gp=LocalGP(sel,x,E,g,H,max(radius,.1));q=x+baseline;_,gb,sig=gp.predict(q);initial=float(np.linalg.norm(gb));best=q.copy();bestnorm=initial;iters=0
        w,V=np.linalg.eigh(H);inv=(V*(1/np.where(abs(w)>1e-4,w,np.where(w<0,-1e-4,1e-4))))@V.T
        for i in range(8):
            p=-inv@gb;p*=min(1.,.4*radius/max(np.linalg.norm(p),1e-30));z=q+p
            if np.linalg.norm(z-x)>radius:z=x+(z-x)*radius/np.linalg.norm(z-x)
            _,gz,sz=gp.predict(z)
            if np.linalg.norm(gz)>=bestnorm or np.linalg.norm(sz[1:])>max(.25*np.linalg.norm(g),1e-7):break
            q,gb,sig=z,gz,sz;best=q.copy();bestnorm=float(np.linalg.norm(gb));iters=i+1
        ok=iters>0 and bestnorm<.8*initial and np.linalg.norm(best-x)<=radius*1.000001
        return (best-x if ok else None),dict(observations=len(sel),microsteps=iters,predicted_gradient_norm=bestnorm,posterior_gradient_sigma_norm=float(np.linalg.norm(sig[1:])),accepted_proposal=bool(ok))
    except (ValueError,np.linalg.LinAlgError,FloatingPointError) as exc:return None,dict(reason='GP_fallback',detail=str(exc))
