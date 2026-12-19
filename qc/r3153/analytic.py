from common import *
from protocol.reference import residual_step,bofill as refB
from advanced import GeometryDomainRejected
from scipy.stats import binomtest
def mechanics():
    rng=np.random.default_rng(3153)
    for _ in range(100):
        B=rng.normal(size=(6,6));H=B+B.T
        p,y,g=rng.normal(size=(3,6))
        assert norm(bofill(H,p,y)-refB(H,p,y))<1e-10
        w,V=np.linalg.eigh(H)
        assert norm(spectral_step(w,V,g,.2)[0]-residual_step(H,g,.2))<1e-10
        S=rng.normal(size=(6,4));M,r,d=multisecant(H,list(zip(S.T,(2*H@S).T)))
        assert r==4 and norm(M@S-2*H@S)<1e-9
    def fail(x):raise RuntimeError('SCF failed residual=1')
    try:local(Oracle(fail),np.zeros(2),[])
    except GeometryDomainRejected:pass
    else:raise AssertionError
    print('PASS 100 equivalence checks and controlled SCF rejection')
def model(name,k):
    def eg(z):
        x,y=z
        if name=='residual':return x+x**3/3+y*y/2,np.array([1+x*x,y])
        if name=='ring':
            t=x*x+y*y-1.
            return t*t+.2*y*y,np.array([4*t*x,4*t*y+.4*y])
        if name=='index2':return (x*x-1)**2+.5*(y*y-1)**2,np.array([4*x*(x*x-1),2*y*(y*y-1)])
        t=y-k*x*x
        b=2.e-7 if name=='soft' else 1.
        E=.25*b*(x*x-1)**2+t*t/2
        g=np.array([b*x*(x*x-1)-2*k*x*t,t])
        if name in ('alias','noise'):
            a,w=((1e-6,2*np.pi/.003) if name=='alias' else (1e-14,4567.))
            E+=a*(1-np.cos(w*x));g[0]+=a*w*np.sin(w*x)
        return E,g
    return eg
def experiment(seed,n,label):
    rng=np.random.default_rng(seed)
    rows=[]
    for name in ('quartic','curved','index2','soft','ring','noise','alias','residual'):
        for j in range(n):
            a=rng.uniform(-np.pi,np.pi);Q=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
            k=rng.uniform(.4,1.4) if name=='curved' else 0.
            fn=model(name,k)
            def eg(z):
                E,g=fn(Q.T@z);return E,Q@g
            x=np.array([rng.uniform(-.55,.55),rng.uniform(-.25,.25)])
            if name=='quartic' and j%2==0:x=np.array([1.,0.])
            if name in ('index2','residual','alias','soft'):x=np.zeros(2)
            if name=='ring':x=np.array([.0,(-1)**j*rng.uniform(.61,1.25)])
            prior=Q[:,int(name=='ring')]
            for variant in ('Q02','memory','recovery','generation','combined','fifo'):
                o=Oracle(eg,76);z=Q@x;log=[];t=time.perf_counter()
                try:
                    if variant in ('generation','combined','fifo') and norm(o.eg(z)[1])<=1.e-5:
                        # Symmetric models: sample both senses of the supplied chemical direction.
                        options=[]
                        for tick in [0,-1,1,-2,2,-3,3,-4,4,-5,5]:
                            y=z+.2*tick*prior
                            E,g=o.eg(y)
                            merit=norm(g)-.01*min(abs(tick),2)
                            options.append((merit,y))
                        if variant!='fifo':z=min(options,key=lambda r:r[0])[1]
                    if variant in ('Q02','generation'):
                        a=refine(o,z,tangent=prior,settings=Settings(gtol=1e-5,radius=.2,maxiter=28))
                        status=a['status'];y=a['x'];ok=a['success']
                    else:
                        a=local(o,z,log,prior=prior,variant=variant)
                        status=a['status'];y=a['z'];ok=status=='index1'
                        if not ok and variant in ('combined','fifo') and o.calls<=50:
                            a=refine(o,y,tangent=prior,settings=Settings(gtol=1e-5,radius=.2,maxiter=28))
                            status=a['status'];y=a['x'];ok=a['success']
                except BudgetExhausted:status='budget_exhausted';ok=False;y=z
                coord=Q.T@y
                if ok:
                    # Independent local reference at h=1e-6, not the optimization stencil.
                    H=np.column_stack([(fn(coord+v)[1]-fn(coord-v)[1])/2e-6 for v in np.eye(2)*1e-6])
                    w=np.linalg.eigvalsh(H)
                    truth=bool(w[0]<-1e-6 and w[1]>1e-6 and norm(fn(coord)[1])<=1e-5)
                else:truth=False
                rows.append(dict(split=label,name=name,seed=j,variant=variant,k=k,Q=Q,x=x,y=coord,
                    status=status,success=bool(ok and truth),false=bool(ok and not truth),calls=o.calls,
                    seconds=time.perf_counter()-t,log=log))
    save_json(raw/f'{label}.json',rows)
    for v in ('Q02','memory','recovery','generation','combined','fifo'):
        r=[a for a in rows if a['variant']==v]
        print(label,v,len(r),sum(a['success'] for a in r),sum(a['false'] for a in r),sum(a['calls'] for a in r))
if __name__=='__main__':
    mechanics()
    if '--holdout' in sys.argv:experiment(315399,8,'holdout')
    else:experiment(3153,3,'train')
