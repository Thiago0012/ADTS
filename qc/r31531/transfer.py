"""No optimization claim. SC02-G Krylov tests with an independent trial."""
from base import *
from reduced import subspace,comparison
from freq_r314 import chart
sys.path.insert(0,str(root/'qc/r315'))
import points
from solv_sc02 import plan
from basis_r7 import basis
from input_r27 import A
import shutil
def tests():
    rng=np.random.default_rng(382)
    for n in [3,7,21,45]:
        for _ in range(40):
            B=rng.normal(size=(n,n));B=B+B.T;g=rng.normal(size=n)
            X,D=subspace(g,lambda x,h:B@x,min(n-1,6),[])
            p=comparison(g,X,D,.08)
            t=X.T@p['step'];r=p['prediction']
            assert norm(r-(g+B@p['step']))<1e-9
            assert norm(D.T@r+p['mu']*t)<1e-8 and norm(t)<=.08000001
            assert p['mu']==0 or abs(norm(t)-.08)<1e-10
    print('PASS 160 reduced KKT checks',flush=True)
def run(name,k):
    d=raw/name;d.mkdir(exist_ok=True)
    label=name+'_350'
    src=Path('/dev/shm/r315/solv/S2')/(label+'.json')
    if not (d/src.name).exists():shutil.copyfile(src,d/src.name)
    a=read(d/src.name);els=a['els'];x=np.array(a['x'])
    cfg=a['settings'];m=np.array([points.native.driver.MASS[i] for i in els])
    assert cfg['surface_scheme']=='sc02' and cfg['overlap_driver']=='evd' and cfg['scf_residual_tol']==1e-11
    assert points.point(d,label,els,x,cfg)['id']==a['id'] and a['engine']==points.engine
    Q=chart(x,m).Q
    def grad(b):
        assert b['out']['residual']<1e-11 and b['out']['solvent_meta']['model']=='SC02-G-bisector-v1'
        return Q.T@np.ravel(b['g'])
    g=grad(a);resrc=points.native.driver.JobResources(1500,d,128)
    b=basis(tuple(els),'sto-3g')
    estimates={}
    for n in (350,590):
        try:
            maps,_,cost=plan(els,x,b,n,resrc)
            estimates[n]=dict(bytes=cost,charts=len(maps))
        except (MemoryError,ValueError) as err:estimates[n]=dict(refused=str(err))
    save_json(d/'planning.json',estimates)
    print(name,estimates,flush=True)
    if not k:return
    log=[];calls=[]
    def eg(y):
        name='p%02d'%len(calls)
        coords=x+(Q@y).reshape(x.shape)
        plan(els,coords,b,350,resrc)
        z=points.point(d,name,els,coords,cfg)
        calls.append(z['id'])
        print(name,z['out']['E'],z['out']['residual'],flush=True)
        return z['out']['E'],grad(z)
    def action(v,h):return (eg(h*v)[1]-eg(-h*v)[1])/(2*h)
    X,D=subspace(g,action,k,log)
    p=comparison(g,X,D,.08)
    e,gn=eg(p['step'])
    h=norm(p['step'])
    row=dict(case=name,dimension=len(g),rank=X.shape[1],fresh=len(calls),gnorm=norm(g),
             predicted=norm(p['prediction']),observed=norm(gn),error=norm(gn-p['prediction']),
             step=h,dE=e-a['out']['E'],outside=p['outside'],classification='DIRECTIONAL_ONLY')
    save_json(d/'trial.json',dict(row=row,log=log,calls=calls,model=p,gradient=gn))
    print(row,flush=True)
if __name__=='__main__':
    tests()
    for arg in sys.argv[1:]:
        name,k=arg.split(':');run(name,int(k))
