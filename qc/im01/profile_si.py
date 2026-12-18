"""Continuation of the archived orthosilicic acid stationary search.
Shooting along a soft mode with sign-indefinite conditional Newton correction.
"""
from native_cases import *
import laboratory
from internal_chart import Internal
from optts_r314 import bofill
sys.path.insert(0,str(root/'research/im01'))
from implicit import position_error
base=raw/'bridge/SiOH4_probe'
previous=read(base/'data.json')
laboratory.lab=raw/'bridge'
def explore(d,s,y):
    x=np.array(previous['center']);Q=np.array(previous['Q']);B=np.array(previous['B'])
    assert s.pid==previous['pid'] and norm(y-x)<1.e-12
    phi=Internal(x,Q,s.native.els);a=np.array(previous['axis'])
    w,V=np.linalg.eigh(B);W=V[:,np.abs(V.T@a)<.5];J=W.T@B@W
    assert W.shape==(21,20) and min(abs(np.linalg.eigvalsh(J)))>1e-4
    d.update(history=[],profile=[],Q=Q,B=B,axis=a,x0=x,status='no_bracket')
    def shoot(t,start):
        b=start.copy();K=J.copy()
        for it in range(8):
            q,A,diag=phi.invert(t*a+W@b,cap=.55)
            z=phi.cart(q)
            if norm(z-x,axis=1).max()>.55:raise ValueError('chart domain')
            E,g=s.eg(z);u=np.linalg.solve(A.T,Q.T@g.ravel());r=W.T@u
            row=dict(t=t,b=b,x=z,E=E,gR=norm(g),g_perp=norm(r),slope=a@u,iteration=it)
            d['history'].append(row)
            print('profile',t,it,row['slope'],row['g_perp'],row['gR'],flush=True)
            if norm(r)<1.e-6:
                d['profile'].append(row)
                return row
            if it:K=bofill(K,b-b0,r-r0)
            b0,r0=b.copy(),r.copy()
            delta=-np.linalg.solve(K,r)
            if norm(delta)>.10:break
            b+=delta
        return None
    left=shoot(0.,np.zeros(20))
    if left is None:d['status']='center_unresolved';return
    for t in [-.16,-.32,-.47,-.535]:
        right=shoot(t,left['b'])
        if right is None:d['status']='transverse_unresolved';return
        if left['slope']*right['slope']<=0:break
        left=right
    else:return
    d['status']='bracket_only'
    for i in range(6):
        f=np.clip(left['slope']/(left['slope']-right['slope']),.1,.9)
        mid=shoot(left['t']+f*(right['t']-left['t']),left['b']+f*(right['b']-left['b']))
        if mid is None:return
        if abs(mid['slope'])<1e-7 and mid['gR']<=1.e-5:
            c=s.certify(mid['x']);d.update(certificate=c,status=c['kind'])
            if c['kind']=='index1':
                s.verify(mid['x'],c)
                d.update(shift=position_error(c),success=position_error(c)<=.00025)
                if not d['success']:d['status']='local_only_position_unresolved'
            return
        if left['slope']*mid['slope']>0:left=mid
        else:right=mid
if __name__=='__main__':
    if not (raw/'bridge/SiOH4_profile/data.json').exists():
        run('bridge/SiOH4_profile',(base/'job.inp').read_text(),Policy(radius=.08,maxiter=60,min_pair_bohr=.35),152,explore,[base/'checkpoint'])
