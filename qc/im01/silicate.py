"""New diagnostic on exactly the last accepted Q02.1 Si(OH)4 center."""
from native_cases import *
import laboratory
from internal_chart import Internal
from optts_r314 import full_hessian,ReducedOracle
from curved import curved
base=Path('/workspace/Q021_lab/raw/G3')
prior=read(base/'C/data.json')
z=np.array(prior['x'])
p=raw/'bridge'
laboratory.lab=p
def action(d,s,y):
    assert s.pid==prior['pid'] and np.array_equal(prior['m'],s.m) and norm(z-y)<1e-12
    Q=chart(z,s.m).Q;phi=Internal(z,Q,s.native.els)
    e,g=s.eg(z)
    assert norm(g)==prior['best'][0]
    H,asym=full_hessian(ReducedOracle(s.view(42),z,Q),np.zeros(21),.003)
    assert np.array_equal(H,read(base/'refresh.json')['B'])
    B=H-phi.connection(np.zeros(21),Q.T@g.ravel())
    w,V=np.linalg.eigh(B);v=V[:,1]
    if v@Q.T@g.ravel()<0:v=-v
    rows=[]
    d.update(center=z,B=B,Q=Q,g=g,axis=v,w=w,points=rows)
    for t in [0.,.10,-.10,.20,-.20]:
        q,J,diag=phi.invert(t*v)
        x=phi.cart(q)
        E,G=s.eg(x)
        h=np.linalg.solve(J.T,Q.T@G.ravel())
        rows.append(dict(t=t,x=x,E=E,gR=norm(G),g=h,dEdt=v@h,atom=diag['atom']))
    d.update(status='direction_only')
    print([(a['t'],a['dEdt'],a['gR']) for a in rows])
if __name__=='__main__':
    dest=p/'Si_source'
    if not dest.exists():
        dest.mkdir()
        for name in ['C','refresh']:
            for f in (base/name/'checkpoint').glob('*.json'):
                if not f.name.endswith('.scf.json'):shutil.copyfile(f,dest/f.name)
    run('bridge/SiOH4_probe',(base/'refresh/job.inp').read_text(),Policy(radius=.08,maxiter=60,min_pair_bohr=.35),47,action,[dest])
