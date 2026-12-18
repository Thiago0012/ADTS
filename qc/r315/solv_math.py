"""Independent invariant scalar probe and zero-exposure congruence."""
from solv_native import *
from atlas_sc02 import atlas,ramp
from response_sc02 import Response
from scipy.linalg import block_diag

def probe(e,x):
    # Deliberately anisotropic in a single frame. |coordinates|^4 has Oh symmetry.
    X=x-x.mean(0)
    G=np.zeros_like(X)
    E=0.
    for a in atlas(e,x):
        y=X@a.Q
        val=np.sum(y**4)*.001
        gy=.004*y**3
        L=gy@a.Q.T
        G+=a.w*(L-L.mean(0)+np.einsum('ijk,jk->i',a.dQ,X.T@gy).reshape(x.shape))+a.dw*val
        E+=a.w*val
    return E,G

def full(e,x,h=1e-5):
    E,G=probe(e,x)
    H=np.stack([(probe(e,x+d)[1]-probe(e,x-d)[1]).ravel()/(2*h) for d in h*np.eye(x.size).reshape(-1,*x.shape)])
    return E,G,H

def sym(case):
    e,x,q=cases(case)
    E,G,H=full(e,x)
    vals=[]
    for R,p,y in moves(x):
        T=np.kron(np.eye(len(e))[p],R.T)
        a,b,c=full([e[j] for j in p],y)
        vals.append([abs(E-a),norm(G[p]@R-b),norm(T@H@T.T-c,2),norm(c-c.T,2)])
    peak=np.max(vals,axis=0)
    return dict(metrics=['dE','dg','dH2','asymmetry2'],maxima=peak,rows=vals,
                passed=bool(np.all(peak[:3]<=[1e-9,1e-7,1e-5])))

def regular():
    rng=np.random.default_rng(315)
    W=rng.normal(size=(6,9))
    K=W@W.T
    d=np.arange(1,7)*.25
    v=rng.normal(size=6)
    f=1-1/78.4
    def model(t):
        b=np.linspace(.1,.9,6)
        b[0],db=ramp(t,0,1)
        db=np.eye(6)[0]*db
        A=Response(K,b,d)
        y,_=A.solve(v)
        Bp=db[:,None]*K*b+b[:,None]*K*db
        Bpp=2*db[:,None]*K*db
        ddb=np.eye(6)[0]*(60*t*(1-t)*(1-2*t) if 0<t<1 else 0.)
        Bpp+=ddb[:,None]*K*b+b[:,None]*K*ddb
        yp=np.linalg.solve(A.B,db*v-Bp@y)
        E=-f*.5*((b*v)@y)
        g=-f*((db*v)@y-.5*y@Bp@y)
        H=-f*((ddb*v)@y+(db*v)@yp-yp@Bp@y-.5*y@Bpp@y)
        active=b>0
        # Eliminate hidden nodes before forming the independent raw reference.
        M=K[np.ix_(active,active)]+np.diag(d[active]/b[active]**2)
        exact=-f*.5*v[active]@np.linalg.solve(M,v[active])
        return E,g,H,min(np.linalg.eigvalsh(A.B)),abs(E-exact)
    rows=[]
    for t in [-.01,0,1e-4,.1,.5,.99,1,1.01]:
        h=1e-5
        E,g,H,lam,delta=model(t)
        a=model(t+h);b=model(t-h)
        rows.append(dict(t=t,E=E,g=g,H=H,lambda_min=lam,raw_difference=delta,
            dg=(a[0]-b[0])/(2*h)-g,dH=(a[1]-b[1])/(2*h)-H))
    return rows

def thresholds():
    # One chart crosses a ramp while others cover the geometry.
    e=['N','H','H','H']
    rows=[]
    for name,target in [('t',.005),('t',.18),('r',3.7),('r',4.9)]:
        hs=[]
        for h in (1.e-4,1.e-5,1.e-6):
            pair=[]
            for sign in (-1,1):
                t=target+sign*h
                r=t if name=='r' else 2.
                theta=np.arcsin(np.sqrt(t)) if name=='t' else 1.
                x=np.array([[0.,0.,0.],[r,0,0],[1.7*np.cos(theta),1.7*np.sin(theta),0],[.1,.2,1.8]])
                pair.append(full(e,x,h*.1))
            hs.append([h,*[norm(a-b) for a,b in zip(*pair)]])
        rows.append(dict(variable=name,target=target,h_E_g_H=hs))
    return rows

def linear():
    rows=[]
    for case in ['HCN','HNC','AlOH','HAlO']:
        e,x,q=cases(case)
        for h in (.5,.1,.01,.001,0.):
            for phi in np.arange(4)*np.pi/4:
                z=x.copy()
                z[-1,1:]=h*np.array([np.cos(phi),np.sin(phi)])
                try:status=len(atlas(e,z))
                except ValueError:status='refused'
                rows.append([case,h,phi,status])
    # A finite angular rule aliases harmonics at multiples of the rule size.
    alias={str(m):[np.mean(np.cos(m*(np.arange(m)*2*np.pi/m+phi))) for phi in [0,np.pi/(2*m)]] for m in [8,16,32,64]}
    return dict(approach=rows,axial_alias=alias)
if __name__=='__main__':
    a={case:sym(case) for case in ['H2O','NH3','trans','cis','SiH2O','SiOH4_590','SiOAl','SiOAl_anion','SiOSi']}
    z=regular();t=thresholds()
    d=dict(probes=a,zero=z,activation=t,linear=linear())
    dump(out/'S1_MATH.json',d)
    print({k:v['maxima'] for k,v in a.items()})
    print('zero',max(r['raw_difference'] for r in z),max(abs(r['dg']) for r in z),max(abs(r['dH']) for r in z))
    print(t)
    assert all(v['passed'] for v in a.values())
