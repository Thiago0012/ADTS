"""Referência algébrica isolada; não é patch nem motor molecular."""
import numpy as np

def residual_step(H,g,radius):
    l,V=np.linalg.eigh(H); z=V.T@g
    def p(mu):
        den=l*l+mu
        return V@np.divide(-l*z,den,out=np.zeros_like(z),where=den>1e-28)
    if np.linalg.norm(p(0))<=radius:return p(0)
    lo,hi=0.,1.
    while np.linalg.norm(p(hi))>radius:hi*=2
    for _ in range(80):
        mid=(lo+hi)/2
        if np.linalg.norm(p(mid))>radius:lo=mid
        else:hi=mid
    return p(hi)

def bofill(H,s,y):
    r=y-H@s; ss=s@s; rr=r@r; rs=r@s
    if ss<1e-24 or rr<1e-24:return H.copy()
    psb=(np.outer(r,s)+np.outer(s,r))/ss-rs*np.outer(s,s)/ss**2
    if abs(rs)<1e-10*np.sqrt(ss*rr):return H+psb
    theta=np.clip(rs**2/(ss*rr),0,1)
    return H+(1-theta)*psb+theta*np.outer(r,r)/rs

def directed_step(J,delta,w,alpha):
    A=np.vstack((np.sqrt(w)[:,None]*J,np.sqrt(alpha)*np.eye(J.shape[1])))
    b=np.r_[np.sqrt(w)*delta,np.zeros(J.shape[1])]
    return np.linalg.lstsq(A,b,rcond=None)[0]

def test():
    rng=np.random.default_rng(3153)
    for _ in range(100):
        A=rng.normal(size=(6,6)); H=(A+A.T)/2; g=rng.normal(size=6)
        p=residual_step(H,g,.1)
        assert np.linalg.norm(p)<=.100000000001
        assert np.linalg.norm(g+H@p)<=np.linalg.norm(g)+1e-12
        s=rng.normal(size=6); y=rng.normal(size=6); B=bofill(H,s,y)
        assert np.linalg.norm(B-B.T)<1e-10 and np.linalg.norm(B@s-y)<1e-9
    H=np.diag([-1.,0.,2.]); g=np.array([1.,1.,1.]); p=residual_step(H,g,.2)
    assert abs(p[1])<1e-14
    J=np.array([[1.,-1.,0.],[0.,1.,-1.]])
    p=directed_step(J,np.array([1.,-1.]),np.ones(2),.01)
    assert np.linalg.norm(J@p-[1,-1])<.02
    print('PASS: 100 random trust/secant cases, singular mode, directed step. No molecular tests.')
if __name__=='__main__':test()
