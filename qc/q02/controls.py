"""Gate 5. No SCF here. Fixed rotated low-rank seeds independent of the P01 suite."""
from identity import *
from optts_r314 import Oracle,Settings,refine,repair
from irc_r314 import connect,Settings as IRC
from integrated_r314 import jsonable
import time
def bif(q):
    x,y=q
    return (x*x-1)**2+.5*(1-2*x*x)*y*y+.5*y**4,np.array([4*x*(x*x-1)-2*x*y*y,(1-2*x*x)*y+2*y**3])
def ablation(seed,enabled):
    n=45
    U=np.linalg.qr(np.random.default_rng(seed).normal(size=(n,n)))[0]
    H=(U*np.r_[-.3,.03,np.full(n-2,.25)])@U.T
    H0=(U*np.r_[.3,-.03,np.full(n-2,.25)])@U.T
    o=Oracle(lambda q:(float(.5*q@H@q),H@q))
    t=time.perf_counter()
    r=refine(o,U[:,:2]@[.17,.21],tangent=U[:,0],H0=H0,settings=Settings(directional_repair=enabled))
    elapsed=time.perf_counter()-t
    digest=hashlib.sha256(json.dumps(jsonable(r),sort_keys=True,allow_nan=False).encode()).hexdigest()
    assert not r['success'] or (norm(r['x'])<5e-6 and r['certificate']['index']==1)
    return dict(seed=seed,repair=enabled,digest=digest,seconds=elapsed,success=r['success'],status=r['status'],
                calls=o.calls,requests=o.requests,models=[(m.get('subtype',m['type']),m['new_calls']) for m in r['models']])
if __name__=='__main__':
    out=raw/'G5'
    a=connect(Oracle(bif,30000),np.zeros(2),IRC(monitor_every=3,integrator='trap_exp'))
    save_json(out/'bifurcation.json',a)
    assert not a['edges'] and a['status']=='endpoint_unconfirmed' and any(
        w.get('warning') for b in a['branches'] for w in b['warnings'])
    checks={}
    for name,H in [('curl',np.array([[-1.,.02],[0.,.3]])),('alias',np.diag([-1.,.3]))]:
        def oracle(x):
            return .5*x@H@x,H@x+(1e5*x**3 if name=='alias' else 0)
        _,d=repair(Oracle(oracle),np.zeros(2),np.eye(2),np.eye(2),.003)
        assert not d['usable']
        checks[name]=d
    rows=[ablation(311,flag) for flag in (False,True)]
    cases=[3140207,3140209,3140211]
    for rep in range(4):
        for k in cases:
            for flag in ((False,True) if rep%2==0 else (True,False)):
                rows.append(dict(rep=rep,**ablation(k,flag)))
    save_json(out/'ablation.json',dict(rejected=checks,warm=rows[:2],paired=rows[2:]))
    for k in cases:
        for flag in (False,True):
            b=[a for a in rows if a['seed']==k and a['repair']==flag]
            assert len(set(a['digest'] for a in b))==1
            print(k,flag,b[0]['calls'],b[0]['status'],np.median([a['seconds'] for a in b]))
