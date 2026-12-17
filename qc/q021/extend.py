"""Only permitted restart of the retracted branch. See G3/extension.txt."""
from laboratory import *
from curved import curved
from optts_r314 import ReducedOracle,full_hessian
a=read(raw/'G3/C/data.json')
z=np.array(a['best'][1]);m=np.array(a['m'])
assert not a['success'] and a['best'][0]<2.74e-4 and np.array_equal(z,a['x'])
margin=4.-norm((z-a['seed'])*np.sqrt(m[:,None]))
def action(d,s,x):
    assert norm(x-z)<1e-13 and s.pid==a['pid'] and np.array_equal(s.m,m)
    E,G=s.eg(z)
    assert norm(G)==a['best'][0]
    Q=chart(z,m).Q
    red=ReducedOracle(s.view(42),z,Q)
    H,asym=full_hessian(red,np.zeros(len(Q.T)),.003)
    w,V=np.linalg.eigh(H)
    w0,V0=np.linalg.eigh(a['final_B'])
    ov=abs(V0[:,0]@V[:,0])
    d.update(refresh=dict(B=H,asym=asym,w=w,w0=w0,overlap=ov,delta=norm(H-a['final_B'],2),
                         HVP=21,global_remaining=margin,previous_cost=a['logical']))
    save_json(raw/'G3/refresh.json',d['refresh'])
    print('refresh',w[:4],ov,asym,flush=True)
    if not(w[0]<-1.e-6 and w[1]>1.e-6 and ov>=.85 and asym<=1.e-5):
        d.update(status='refresh_refused');return
    curved(s,z,H,s.native.els,d,reserve=92)
    d['variant']='C+refresh'
    d['global_displacement']=norm((d['x']-a['seed'])*np.sqrt(m[:,None]))
    assert d['global_displacement']<=4.
run('G3/refresh',coords((old/'G4/history/replay.inp').read_text(),z),
    Policy(radius=.08,min_pair_bohr=.35,maxiter=40,maxdist=margin),280-a['logical'],action,[raw/'G3/C/checkpoint'])
