from base import *
from coordinates import memory,model,local_gradient
from internal_chart import Internal
from freq_r314 import chart
from advanced import GeometryDomainRejected
from types import SimpleNamespace
from refinement import unit
from bridge import optimize

def covariance():
    rng=np.random.default_rng(3153103);records=[]
    for name in ('SiOH4_590','SiOSi','SiOAl'):
        a=read(raw/name/(name+'_350.json'));x=np.array(a['x']);e=a['els']
        from run import native
        m=np.array([native.driver.MASS[k] for k in e]);Q=chart(x,m).Q
        C=Internal(x,Q,e);n=len(Q.T)
        g=Q.T@np.ravel(a['g'])
        H=rng.normal(size=(n,n));H=.02*(H+H.T)
        for _ in range(6):
            q=.02*unit(rng.normal(size=n));r=g+H@q
            eta,b,K=model(C,q,r,H)
            u=unit(rng.normal(size=n));h=2.e-5
            def sample(z):
                w=C.invert(z)[0]
                return local_gradient(C,w,g+H@w)[2]
            fd=(sample(eta+h*u)-sample(eta-h*u))/(2*h)
            B,J,_=C.evaluate(q)
            naive=np.linalg.inv(J).T@H@np.linalg.inv(J)
            p=q+.01*u
            state,_=memory(C,q,r,H,[(q,r,p,g+H@p)],1e-9)
            mid,v,y,length,_=state.pairs[0]
            a0=local_gradient(C,p,g+H@p)
            sec=norm(y*length-(a0[2]-b))+norm(v*length-(a0[0]-eta))
            records.append(dict(case=name,corrected=norm(fd-K@u),naive=norm(fd-naive@u),secant=sec))
    table('coordinates.csv',records)
    print('Taylor only (native centers, synthetic Hessians)',len(records),
          max(i['corrected'] for i in records),min(i['naive'] for i in records))
    assert max(i['corrected'] for i in records)<1e-6 and max(i['secant'] for i in records)<1e-12

def epochs():
    # Manufactured molecular chart. Affine quadratic in a fixed vibrational basis.
    a=read(here/'inputs/NH3/ref.json');m=np.array(a['masses_u'])
    x=np.array(a['geometry_bohr']);Q=chart(x,m).Q
    s=np.repeat(np.sqrt(m),3)
    w=np.array([-.1,.13,.25,.31,.36,.54])
    zstar=np.array([.55,.3,.2,.05,-.12,.16])
    F=s[:,None]**2*Q
    def eg(y):
        z=F.T@(y-x).ravel()-zstar
        return .5*z@(w*z),(F@(w*z)).reshape(x.shape)
    o=Oracle(eg)
    def verify(y,quota):
        from optts_r314 import ReducedOracle
        return fixed_certificate(ReducedOracle(quota,y,chart(y,m).Q),np.zeros(6))
    session=o
    session.m=m;session.s=s;session.native=SimpleNamespace(cfg={});session.certify=verify
    session.policy=SimpleNamespace(maxiter=36,h=.003,gtol=1e-5,ctol=1e-6)
    hist=[];result,y=optimize(session,o,x,Q,None,hist)
    error=norm(F.T@(y-x).ravel()-zstar)
    print('moving chart',result['status'],error)
    save_json(raw/'moving.json',dict(history=hist,error=error,status=result['status']))
    assert any(i['action']=='transport' and i['kept'] for i in hist)
    assert error<.002 and result['status']=='index1'
if __name__=='__main__':covariance();epochs()
