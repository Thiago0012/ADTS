"""21D curved trough with known saddle. Sensitivity to stiff-mode correction."""
from identity import *
from dataclasses import replace
def run(mod):
    n=21
    z=np.zeros(n);z[1]=1.
    rows=[]
    for k in (.08,.23,.51):
        def eg(x):
            d=x[-1]-k*(x[1]-1)**2
            g=x.copy()*.2
            g[0]=-.0015*x[0]
            g[1]=.0004*x[1]-1.4*k*(x[1]-1)*d
            g[-1]=.7*d
            E=-.00075*x[0]**2+.0002*x[1]**2+.35*d*d+.1*x[2:-1]@x[2:-1]
            return float(E),g
        for flag in (False,True):
            H=np.diag(np.r_[-.0015,.0004,np.full(n-3,.2),.7])
            s=mod.Settings(gtol=1.e-7,radius=.08,maxiter=60,transverse_correction=flag)
            a=mod.refine(mod.Oracle(eg),z,H0=H,tangent=np.eye(n)[0],settings=s)
            target=z.copy();target[1]=0.;target[-1]=k
            assert not a['success'] or (a['certificate']['index']==1 and norm(a['x']-target)<.001)
            rows.append(dict(k=k,flag=flag,calls=a['new_calls'],status=a['status'],success=a['success'],error=norm(a['x']-target),
                        corrected=sum(bool((h.get('transverse') or {}).get('used')) for h in a['history']),trajectory=a))
            print(k,flag,a['status'],a['new_calls'],rows[-1]['corrected'])
    return rows
if __name__=='__main__':
    import optts_r314 as mod
    save_json(raw/'G5/valley.json',run(mod))
