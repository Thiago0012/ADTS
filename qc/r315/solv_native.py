from solv_control import cases
from points import *
from fd import finite
from scipy.spatial.transform import Rotation
from solv_sc02 import plan
from basis_r7 import basis
from freq_r314 import empirical_from_oracle,spectrum_ok
from scipy.optimize import minimize
out=here/'results'
raw=work/'solv'
def cfg(q,n=350):
    return dict(aqueous,surface_scheme='sc02',surface_n=n,charge=q,solver='dense')
def moves(x):
    gen=np.random.default_rng(315)
    for R in list(Rotation.random(20,random_state=gen).as_matrix())+[np.diag([-1.,1.,1.]),np.eye(3)]:
        p=gen.permutation(len(x))
        yield R,p,x[p]@R+gen.uniform(-3,3,3)
def check(case):
    e,x,q=cases(case)
    name=case+'_350'
    folder=raw/'S1'
    dat=finite(folder,name,e,x,cfg(q),np.random.default_rng(315).normal(size=(2,x.size)))
    c=point(folder,name,e,x,cfg(q))
    rows=[]
    for i,(R,p,y) in enumerate(moves(x)):
        d=point(folder,name+f'_m{i}',[e[j] for j in p],y,cfg(q))
        g=np.array(d['g'])
        rows.append(dict(move=i,dE=abs(c['out']['E']-d['out']['E']),dg=norm(g-np.asarray(c['g'])[p]@R),
            force=norm(g.sum(0)),torque=norm(np.cross(y-y.mean(0),g).sum(0))))
    stats={k:max(a[k] for a in rows) for k in ['dE','dg','force','torque']}
    stats['fd_at_min']=max(abs(a['delta']) for a in dat if a['h']==.00075)
    dump(out/f'S1_{case}.json',dict(stats=stats,checks=rows,fd=dat))
    print('S1',case,stats,flush=True)
    assert stats['dE']<=1e-9 and stats['dg']<=1e-7 and stats['fd_at_min']<1e-6
if __name__=='__main__':
    for name in sys.argv[1:]:check(name)
