"""Independent finite displacements about the 590-node certificate. No IRC inference."""
from solv_native import *
def torsion(x):
    u=x[1]-x[0]
    u/=norm(u)
    a=x[2]-x[0];b=x[3]-x[1]
    return np.arctan2(u@np.cross(a,b),a@b-(a@u)*(b@u))
for case in sys.argv[1:]:
    p=work/'solv_tests'/(case+'590')/'result.json'
    c=json.loads(p.read_text())['certificate']
    assert spectrum_ok(c) and c['index']==1
    x=np.asarray(c['geometry_bohr'])
    v=np.asarray(c['unstable_mode'])
    results=[]
    for n in [590,974]:
        def run(h):
            r=point(raw/'mode',f'{case}_{n}_{h}',cases(case)[0],x+h*v,cfg(0,n))
            assert r['out']['solvent_meta']['surface_points']==4*n
            return r['out']['E'],np.asarray(r['g'])
        E,g=(c['E'],np.array(c['samples'][0]['g'])) if n==590 else run(0)
        for h in [.02,.01]:
            left,a=run(-h)
            right,b=run(h)
            t=torsion(x)
            delta=[np.angle(np.exp(1j*(torsion(x+s*h*v)-t))) for s in [-1,1]]
            curv=np.sum((b-a)*v)/(2*h)
            results.append(dict(n=n,h=h,E=E,g0=norm(g),dEdq=np.sum(g*v),delta_torsion_rad=delta,
                dE_minus=left-E,dE_plus=right-E,curvature_G=curv,curvature_E=((left-E)+(right-E))/h**2,
                eigenvalue590=c['eigenvalues'][0]))
            dump(out/('MODE_'+case+'.json'),results)
