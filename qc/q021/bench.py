from common import *
from optts_metric_r314 import search
from optts_r314 import refine,fixed_certificate
from replay import check
from types import SimpleNamespace
from valley import run
import optts_r314
def suite(seed):
    rng=np.random.default_rng(seed)
    for n in (6,21,45):
        U=np.linalg.qr(rng.normal(size=(n,n)))[0]
        for k in [.08,.23,.51]:
            # Q02 stiff curved trough and two unrelated rotations.
            def f(x):
                q=U.T@x;z=q[-1]-k*(q[1]-1)**2
                g=q*.2;g[0]=-.0015*q[0];g[1]=.0004*q[1]-1.4*k*(q[1]-1)*z;g[-1]=.7*z
                return -.00075*q[0]**2+.0002*q[1]**2+.35*z*z+.1*q[2:-1]@q[2:-1],U@g
            B=(U*np.r_[-.0015,.0004,np.full(n-3,.2),.7])@U.T
            yield f,U[:,1],B,U[:,0],k*U[:,-1],f'trough_{n}_{k}'
        h=np.geomspace(.001,1,n-1)
        a=.5*rng.normal(size=n-1)
        def f(x):
            q=U.T@x;t=q[0];z=q[1:]-a*t*t
            return (t*t-1)**2+.5*z@(h*z), U@np.r_[4*t*(t*t-1)-2*t*a@(h*z),h*z]
        q=.17;t=np.r_[q,a*q*q];H=np.diag(np.r_[12*q*q-4+4*q*q*a@(h*a),h])
        H[0,1:]=H[1:,0]=-2*q*h*a
        yield f,U@t,U@H@U.T,U[:,0],np.zeros(n),f'valley_{n}'

def ablation(seed):
    result=[]
    for f,x,H,v,target,tag in suite(seed):
        D=np.eye(len(x))*1.e-5
        FD=np.column_stack([(f(x+h)[1]-f(x-h)[1])/2.e-5 for h in D])
        assert norm(FD-H)<1e-7
        for policy in ['Q02','A','AB','ABC']:
            o=Oracle(f,400)
            if policy=='Q02':
                r=refine(o,x,tangent=v,H0=H,settings=Settings(gtol=1.e-7,radius=.08,maxiter=60))
                c=r['certificate']
            else:
                r=search(o.eg,x,H,axis=v,variant=policy,gtol=1.e-7,radius=.08,maxiter=60)
                c=fixed_certificate(o,r['x']) if r['status']=='candidate' else None
            approved=bool(c and c['kind']=='index1' and norm(f(r['x'])[1])<=1e-7)
            dist=norm(r['x']-target)
            assert not approved or dist<.001
            result.append(dict(case=tag,policy=policy,approved=approved,distance=dist,calls=o.calls,
                status=r['status'],error_h=norm(FD-H),trace=r['history']))
    save_json(raw/f'G1/ablation_{seed}.json',result)
    for s in ['Q02','A','AB','ABC']:
        a=[q for q in result if q['policy']==s]
        print(seed,s,sum(t['approved'] for t in a),len(a),sum(t['calls'] for t in a))
if __name__=='__main__':
    d=raw/'G1'
    ablation(int(sys.argv[1]))
    if len(sys.argv)>2:
        save_json(d/'valley.json',run(optts_r314))
        prior=read(old/'G5/economy/grid_benchmark.json')['rows']
        grid=read(d/'grid_benchmark.json')['rows']
        for a,b in zip(prior,grid,strict=True):
            assert a['seed']==b['seed'] and a['surface']==b['surface']
            for alg in ('P01','portfolio','R22'):
                assert (a[alg]['success'],a[alg]['calls'])==(b[alg]['success'],b[alg]['calls'])
        print('grid',len(grid))
