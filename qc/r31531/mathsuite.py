from base import *
def generator(name,file):
    ns={'np':np}
    fun=next(d for d in ast.parse((root/file).read_text()).body if isinstance(d,ast.FunctionDef) and d.name==name)
    exec(compile(ast.Module(body=[fun],type_ignores=[]),file,'exec'),ns)
    return ns[name]
suite=generator('suite','qc/q021/bench.py')
model=generator('model','qc/r3153/analytic.py')
def cases(seed):
    rng=np.random.default_rng(seed)
    for n in [2,7,17]:
        for name in ('quartic','curved','ring','index2','residual','soft','alias','noise','doublezero','condition'):
            Q=np.linalg.qr(rng.normal(size=(n,n)))[0]
            fn=model(name,rng.uniform(.3,1.4))
            x=rng.normal(0,.13,n);axis=Q[:,0]
            if name=='ring':x[:2]=[.02,.79];axis=Q[:,1]
            if name in ('index2','residual','soft','alias','doublezero'):x*=0
            if name=='quartic':x*=0;x[0]=1.
            diag=np.geomspace(.008,3,n-2)
            def f(y):
                q=Q.T@y
                if name=='condition':
                    w=np.r_[-.03,np.geomspace(1.e-5,2,n-1)]
                    return .5*q@(w*q),Q@(w*q)
                if name=='doublezero':
                    return sum(q**4)/4,Q@(q**3)
                E,g=fn(q[:2])
                return E+.5*q[2:]@(diag*q[2:]),Q@np.r_[g,diag*q[2:]]
            yield f,Q@x,axis,None,name+'_'+str(n)
    for f,x,H,v,target,tag in suite(seed+1):yield f,x,v,target,tag
def mechanical():
    rng=np.random.default_rng(730)
    errors=[]
    for n in [3,9,32]:
        for _ in range(24):
            A=rng.normal(size=(n,n));P=A+A.T
            U=rng.normal(size=(n,5));U/=norm(U,axis=0)
            Y=rng.normal(size=U.shape);w=np.exp(rng.uniform(-3,0,5))
            B,d=fit(P,U,Y,w)
            r=(B@U-Y)*w@U.T
            G=.5*(r+r.T)+1.e-4*(B-P)
            T=np.linalg.qr(rng.normal(size=(n,n)))[0]
            C,_=fit(T@P@T.T,T@U,T@Y,w)
            s=State(np.zeros(n),P)
            for u,y in zip(U.T,Y.T):s.add(np.zeros(n),u*.07,y*.07)
            t,R,a=s.move(np.zeros(n),T)
            assert norm(R-T)<1.e-10 and s.move(np.zeros(n),.9*T)[0] is None
            errors.append(max(norm(G),norm(B-B.T),norm(C-T@B@T.T),norm(t.P-T@s.matrix(np.zeros(n),'full')[0]@T.T)))
    assert max(errors)<1e-8
    U=np.array([[1.,1.],[0.,1e-12]])
    _,d=fit(np.eye(2),U,np.eye(2),np.ones(2))
    assert d['rank']==1
    print('72 matrices. Maximum residual',max(errors),'near-duplicate rank',d['rank'])
def trial(f,x,v,target,tag,arm):
    t=time.perf_counter();o=Oracle(f,300);log=[];cert=None;y=x.copy();status='unknown'
    def verify(z):return fixed_certificate(o,z)
    try:
        if arm=='Q02':
            a=refine(o,x,tangent=v,settings=Settings(gtol=1.e-5,radius=.2,maxiter=36))
            y=a['x'];status=a['status'];cert=a['certificate'];log=a['history']
        elif arm=='AB':
            H,_=full_hessian(o,x,.003)
            a=search(o.eg,x,H,axis=v,variant='AB',gtol=1.e-5,radius=.2,maxiter=36,log=log)
            y=a['x'];status=a['status']
            if status=='candidate':cert=verify(y);status=cert['kind']
        else:
            if arm=='3153':a=local(o,x,log,prior=v,maxiter=36,verify=verify)
            else:a=solve(o,x,log,verify,axis=v,mode=arm)
            y=a['z'];status=a['status']
        if status=='index1':cert=verify(y)
    except BudgetExhausted:status='budget'
    seconds=time.perf_counter()-t
    claim=status=='index1' and cert and cert['kind']=='index1'
    H=np.column_stack([(f(y+d)[1]-f(y-d)[1])/2.e-6 for d in 1.e-6*np.eye(len(y))])
    w=np.linalg.eigvalsh((H+H.T)/2)
    truth=w[0]<-1.e-6 and w[1]>1.e-6 and norm(f(y)[1])<=1.e-5
    dist=norm(y-target) if target is not None else None
    return dict(case=tag,arm=arm,calls=o.calls,seconds=seconds,status=status,claim=bool(claim),
        false=bool(claim and not truth),success=bool(claim and truth and (dist is None or dist<.002)),
        g=norm(f(y)[1]),min1=w[0],min2=w[1],distance=dist,log=log,x=x,y=y)
def run(split,seed):
    rows=[]
    for f,x,v,target,name in cases(seed):
        for arm in ['Q02','AB','3153','full','central','no_memory','no_probe','no_normal','accepted_only']:
            rows.append(trial(f,x,v,target,name,arm))
    save_json(raw/(split+'.json'),rows)
    table(split+'.csv',[{k:v for k,v in a.items() if k not in ['x','y','log']} for a in rows])
    for arm in dict.fromkeys(a['arm'] for a in rows):
        r=[a for a in rows if a['arm']==arm]
        print(arm,len(r),sum(a['success'] for a in r),sum(a['calls'] for a in r),sum(a['false'] for a in r))
        if arm=='full':print([(a['case'],a['status']) for a in r if not a['success']])
    assert not any(a['false'] for a in rows if a['arm']=='full')
if __name__=='__main__':
    mechanical()
    if '--reserved' in sys.argv:run('reserved',3153107)
    else:run('training',3153101)
