from common import *
from optts_metric_r314 import *
from optts_r314 import spectral_step
sys.path.insert(0,str(raw/'G0'))
from math_checks import solve_metric_tr
from scipy.optimize import minimize
r=np.random.default_rng(3140210)
a=[]
for n in [6,21,45,90]:
    for k in range(7):
        O=np.linalg.qr(r.normal(size=(n,n)))[0]
        l=np.geomspace(10**(-3-k%4),1,n);l[0]*=-1
        B=(O*l)@O.T
        def spd():
            X=r.normal(size=(n,n));return X.T@X/n+.3*np.eye(n)
        W,C=spd(),spd()
        g=r.normal(size=n);R=.25
        p,d=tr(B,g,W,R,C)
        ref,_=solve_metric_tr(B,g,W,R,C)
        P=np.linalg.qr(r.normal(size=(n,n)))[0]
        z=tr(P.T@B@P,P.T@g,P.T@W@P,R,P.T@C@P)[0]
        delta=norm(p-P@z)
        eq=norm(tr(B,g,np.eye(n),R)[0]-spectral_step(l,O,g,R)[0])
        assert max(delta,eq,norm(p-ref))<1.e-10
        d.update(n=n,cov=delta,identity=eq,reference=norm(p-ref))
        if n==6:
            f=lambda y:.5*(g+B@y)@C@(g+B@y)
            m=minimize(f,np.zeros(n),jac=lambda y:B.T@C@(g+B@y),method='SLSQP',
                constraints=[dict(type='ineq',fun=lambda y:R**2-y@W@y,jac=lambda y:-2*W@y)],options=dict(ftol=1e-13,maxiter=500))
            d['SLSQP']=abs(f(m.x)-f(p))/max(1.,f(p))
            assert d['SLSQP']<1e-7 and m.x@W@m.x<=R**2+1e-7
        a.append(d)
B=np.array([[-.4,.2,.1],[.2,2.,.1],[.1,.1,.3]])
g=np.array([.1,-.2,.05])
err=norm(schur(B,g,[1.,0.,0.])[0]+np.linalg.solve(B,g))
assert err<1.e-12
try:schur(np.diag([-1.,-1.,1.]),g,[1.,0.,0.])
except ValueError:pass
else:raise AssertionError
cases={}
els=lambda name:(lambda d:(d['elements'],np.array(d['geometry'])))(native.driver.parse(name))
for name,(e,x) in dict(Si=els(old/'G4/history/replay.inp'),NH3=els(root/'qc/q02/inputs/TS.inp'),SN2=els(root/'qc/sc01/inputs/SN2_HF_974.inp'),
     CO2=(['O','C','O'],np.array([[-2.,0,0],[0.,0,0],[2.,0,0]])),H2=(['H','H'],np.array([[0.,0,0],[1.4,0,0]])),
     fragment=(['H','H','H','H'],np.array([[0.,0,0],[1.4,0,0],[0.,5,0],[0,5,1.4]]))).items():
    m=np.array([native.driver.MASS[t] for t in e])
    Q=chart(x,m).Q;P=Wilson(x,e)
    rr=P.rows(x,Q);y,J,k,names=rr
    v=unit(r.normal(size=Q.shape[1]));dx=(Q@v).reshape(x.shape)
    errors=[]
    for h in [1.e-4,5.e-5]:
        D=(P.rows(x+h*dx,Q)[0]-P.rows(x-h*dx,Q)[0])/(2*h)
        errors.append(norm(D-J@v)/max(1.e-12,norm(J@v)))
    W,t=metric(np.eye(len(v)),rr,0.)
    O=np.linalg.qr(r.normal(size=(3,3)))[0];O[:,0]*=np.linalg.det(O)
    j=r.permutation(len(x));u=x[j]@O+1.;L=(Q.reshape(len(x),3,-1)[j].transpose(0,2,1)@O).transpose(0,2,1).reshape(Q.shape)
    T=Wilson(u,[e[i] for i in j]).rows(u,L)
    rot=norm(W-metric(np.eye(len(v)),T,0.)[0])
    rigid=P.rows(x,np.eye(x.size))[1]@(chart(x,m).rigid/chart(x,m).scale[:,None])
    cases[name]=dict(fd=errors,rotation=rot,rigid=norm(rigid),dimension=len(v),**t)
    assert max(errors)<1e-6 and rot<1e-10 and norm(rigid)<1e-9,(name,cases[name])
B=np.diag([-4.,10.])
def valley(x):
    u,y=x;z=y-1.2*u*u
    return (u*u-1)**2+5*z*z,np.array([4*u*(u*u-1)-24*u*z,10*z])
z,h,why=profile(valley,np.array([-.19,.02]),B,np.array([1.,0.]))
assert z is not None and norm(z)<1.e-6
der=max(abs(w['multiplier']-4*w['q'][0]*(w['q'][0]**2-1)) for w in h if w['residual']<1e-9)
assert der<1e-8
assert profile(valley,np.zeros(2),-np.eye(2),np.array([1.,0.]))[0] is None
assert profile(lambda x:(x[0],np.array([1.,0.])),np.zeros(2),B,np.array([1.,0.]))[0] is None
assert search(lambda x:(x[0]+x[0]**3/3,np.array([1+x[0]**2])),[0.],np.zeros((1,1)))['status']!='candidate'
cross=[]
for w in [-1.e-6,0.,1.e-6]:
    H=np.diag([-1.+w,-1.-w,1.])
    p=unit(np.array([1.,2.,0.]))
    v,diag=follow(H,p,p)
    assert abs(v@p)>1-1.e-10 and diag['block']==2
    cross.append(diag)
save_json(raw/'G1/algebra.json',dict(trust=a,schur=err,geometry=cases,profile=h,derivative_error=der,cross=cross))
print('PASS',len(a),max(x['kkt'] for x in a),cases.keys(),why)
