"""Stationary tests constrained only in the search, unrestricted nuclear Q01 certificate."""
from solv_native import *
def templates(case):
    if case=='H2O':
        return [1.44,1.12],lambda a,b:[[0,0,0],[a,0,b],[-a,0,b]]
    if case=='NH3':
        return [1.902],lambda r:[[0,0,0],[r,0,0],[-r/2,.5*r*np.sqrt(3),0],[-r/2,-.5*r*np.sqrt(3),0]]
    if case not in ('trans','cis'):raise ValueError(case)
    sign=-1 if case=='trans' else 1
    return ([1.32,1.66,1.85] if sign==-1 else [1.325,1.814,1.82]),lambda a,b,c:[[-a,0,0],[a,0,0],[-b,c,0],[b,sign*c,0]]
class Oracle:
    def __init__(self,case,els,q,n,limit):
        self.path=raw/'Q01'/(case+'_'+str(n))
        self.e=els
        self.cfg=cfg(q,n)
        self.limit=limit
        self.keys=set()
    def eg(self,x):
        key=hashlib.sha256((' '.join(self.e)).encode()+np.asarray(x,'<f8').tobytes()).hexdigest()
        self.keys.add(key)
        if len(self.keys)>self.limit:raise RuntimeError('per-case budget')
        z=point(self.path,key,self.e,x,self.cfg)
        if 'error' in z:raise RuntimeError(z['error'])
        return z['out']['E'],np.asarray(z['g'])

def qualify(case,n,limit):
    e,_,q=cases(case)
    job=Oracle(case,e,q,n,limit)
    dest=out/f'Q01_{case}_{n}.json'
    x0,f=templates(case)
    J=np.array([f(*z) for z in np.eye(len(x0))])
    opt=[]
    def obj(t):
        x=np.array(f(*t),float)
        E,g=job.eg(x)
        opt.append(dict(t=t,x=x,E=E,g=g))
        return E,J.reshape(len(x0),-1)@g.ravel()
    d=dict(status='INCONCLUSIVE',case=case,n=n,opt=opt)
    try:
        a=minimize(obj,x0,method='BFGS',jac=True,options=dict(gtol=1e-8,maxiter=20))
        d.update(optimizer_status=str(a.message))
        x=np.array(f(*a.x),float)
        m=np.array([native.driver.MASS[s] for s in e])
        c=empirical_from_oracle(job,x,m)
        d.update(certificate=c)
        if spectrum_ok(c):
            d.update(status='PASS',index=c['index'])
        if case=='H2O' and n==350 and d['status']=='PASS':
            def H(t):
                Q=np.array(t['chart_Q'])*np.repeat(t['masses_u'],3)[:,None]
                return Q@t['projected_hessian']@Q.T
            d['symmetry']=[]
            for i,(R,p,y) in enumerate(moves(x)):
                if i not in (0,20):continue
                T=np.kron(np.eye(len(e))[p],R.T)
                job.e=[e[j] for j in p]
                v=empirical_from_oracle(job,y,m[p])
                if not spectrum_ok(v):raise RuntimeError('unresolved rotated certificate')
                d['symmetry'].append(dict(move=i,certificate=v,
                  dH=norm(T@H(c)@T.T-H(v),2),dcm=max(abs(np.array(c['frequencies_cm1'])-v['frequencies_cm1']))))
    except Exception:
        d.update(status='INCONCLUSIVE',error=traceback.format_exc())
    d['calls']=len(list(job.path.glob('*.json')))
    dump(dest,d)
    print(case,n,d['status'],d['calls'],d.get('certificate',{}).get('frequencies_cm1'),d.get('error','')[-160:],flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        case,n,limit=arg.split(':')
        qualify(case,int(n),int(limit))
