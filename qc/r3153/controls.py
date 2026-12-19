"""Map, derivative and geometry controls. No new electronic calls."""
from candidates import *
from portfolio import manifest
from protocol.reference import directed_step
from scipy.spatial.transform import Rotation
from tempfile import TemporaryDirectory
from run import ResumeMixin
from copy import deepcopy

def goal(i,j,r):return dict(pair=[str(i),str(j)],r_bohr=r,weight=1.)
def negative():
    base=read(inputs/'G4_short/spec.json')
    def check(m):
        with TemporaryDirectory() as td:
            p=Path(td)/'spec.json';save_json(p,m)
            return manifest(p,['O','O','H','H'],dict(charge=0,mult=1,budget=m['budget'],geometry=ends('trans')[0]),'optts')
    check(base)
    bad=deepcopy(base);bad['atoms'][0]['id']='3'
    tests=[dict(base,goals=[goal(1,2,1.),goal(1,3,1.),goal(2,3,3.)]),
        dict(base,charge=False),dict(base,goals=None),dict(base,torsion='3124'),bad,dict(base,budget=0),dict(base,goals=[goal(1,1,2.)]),dict(base,goals=[goal(1,2,.1)]),
        dict(base,goals=[goal(1,2,2.),goal(2,1,3.)]),dict(base,charge=1),dict(base,product={}),
        dict(base,fragments=[['1','2'],['1','3','4']]),dict(base,product=dict.fromkeys(ids(base),[0.,0.,0.]))]
    for m in tests:
        try:check(m)
        except ValueError as e:print('rejected',str(e))
        else:raise AssertionError('accepted invalid input')
    o=ResumeMixin();o.pid=read(raw/'G2_NH3_ADV/policy.json')['pid']
    try:o.sources([raw/'G2_water_ADV'],True)
    except ValueError as e:assert 'checkpoint protocol mismatch' in str(e);print(e)
    else:raise AssertionError()
    x,p=ends('trans')
    mass=np.array(reference('trans')['certificate']['masses_u'])
    rot=Rotation.from_rotvec([1.,.5,-.4]).as_matrix()
    ix=[1,0,3,2];b=deepcopy(base)
    b['atoms']=[b['atoms'][i] for i in ix]
    b['product']={k:np.array(z)@rot+1 for k,z in b['product'].items()}
    b['fragments']=[['2','4'],['1','3']]
    check(b)
    for key,f in paths(x,base,mass).items():
        assert distance(x,f(0),mass)<1e-10 and distance(p,f(1),mass)<1e-10
        g=paths(x[ix]@rot+1,b,mass[ix])[key]
        err=max(distance(f(t)[ix],g(t),mass[ix]) for t in (.25,.5,.75))
        print('permutation+rotation+fragment',key,err)
        assert err<1e-9
    m=dict(base,goals=[goal(1,2,2.8),goal(1,3,1.7)])
    r,J,w=descriptors(x,m);v=x*.29
    fd=(descriptors(x+v*1e-6,m)[0]-descriptors(x-v*1e-6,m)[0])/2e-6
    assert norm(fd-J@v.ravel())<1e-8
    Q=chart(x,mass).Q;p=directed_step(J@Q,-r,w,.01)
    print('Jacobian',norm(fd-J@v.ravel()),'normal residual',norm((J@Q).T@(w*(r+J@Q@p))+.01*p))
    assert norm((J@Q).T@(w*(r+J@Q@p))+.01*p)<1e-10

def bridge(name):
    with TemporaryDirectory() as td:
        geom=Path(td)/'source.inp'
        geom.write_text((root/'qc/im01w/inputs'/f'{name}.inp').read_text().replace('OptTS Freq IRC','OptTS'))
        d=native.driver.parse(geom)
    e,x,q=d['elements'],np.array(d['geometry']),d['charge']
    mass=np.array([native.driver.MASS[a] for a in e])
    attack=[goal(2,10,3.2),goal(10,11,4.4)]
    transfer=[goal(2,3,3.),goal(3,11,1.82)]
    tag='G3_plan_'+name
    case=design(tag,e,x,100,q=q,water=True,extra=dict(goals=attack+transfer,fragments=[
        list(map(str,range(1,10))),list(map(str,range(10,len(e)+1)))]))
    m=read(case/'spec.json')
    folder=raw/tag
    if not folder.exists():
        sys.argv=['adts-r315',str(case/'job.inp'),'--out',str(folder),'--advanced',str(case/'spec.json'),'--plan']
        try:assert main(r315=True)==0
        except ValueError as err:
            if 'SC01 needs' not in str(err):raise
            save_json(folder/'refusal.json',dict(status='DOMAIN_REJECTED',error=str(err)))
    if (folder/'refusal.json').exists():print(tag,read(folder/'refusal.json'))
    records=[]
    for name,first in [('concerted',attack+transfer),('proton_first',transfer),('attack_first',attack)]:
        y,h=directed(x,dict(m,goals=first),mass,3)
        z,k=directed(y,m,mass,3)
        d0,d1=[norm(descriptors(a,m)[0]) for a in (x,z)]
        print(tag,name,len(h+k),d0,d1)
        records.append(dict(origin=name,x=z,steps=h+k,initial=d0,final=d1,accepted=False,reason='geometry_only_no_Eg'))
    save_json(folder/'proposals.json',records)
if __name__=='__main__':
    negative()
    for name in ['SiOSi_350','SiOAl','SiOAl_anion']:bridge(name)
