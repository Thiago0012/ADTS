"""Independent central stencils. No Hessian or mode reuse in the reference."""
from jobs import *
sys.path.insert(0,str(here.parent/'sc01'))
from native import KEYS, Q as rot, P
from freq_r314 import chart,analyze_cartesian,signed_cm
from integrated_r314 import save_json
from numpy.linalg import norm
from scipy.optimize import brentq
driver=native.driver

def examine(label,s,action):
    p=raw/'ref'/label
    p.mkdir(parents=True)
    file=p/'ref.inp'
    file.write_text(s)
    d=driver.parse(file)
    native.Oracle.resolve_profile(d)
    x=np.array(d['geometry'])
    els=d['elements']
    m=np.array([driver.MASS[e] for e in els])
    res=driver.JobResources(d['memory_mib'],p,d['block'])
    plan=driver.resource_plan(driver.plan(d,res),d)
    if not plan['plan_passed']:raise MemoryError(plan)
    rep=native.Report(p,'ref',els,False,'NORMAL')
    res.reporter=rep.event
    driver.set_num_threads(d['threads'])
    cfg={k:d[k] for k in KEYS}
    cfg.update(name=d['basis'],grid=tuple(d['grid']),res=res,initial_geometry=x.copy())
    o=native.Oracle(els,cfg,p,d['budget'],rep)
    r=dict(label=label,plan=plan,m=m,x=x.copy(),protocol=o.pid,points=[])
    t=time.perf_counter()
    def ev(z):
        start=time.perf_counter()
        e,g=o.eg(z)
        b=chart(z,m)
        rigid=norm(b.rigid.T@(g.ravel()/b.scale))
        r['points'].append(dict(E=e,g=g,x=z.copy(),key=o.key(z),rigid=rigid,seconds=time.perf_counter()-start))
        return e,g.ravel()
    try:
        with driver.threadpool_limits(limits=d['threads']):action(r,ev,x,chart(x,m))
    except Exception:
        r['error']=traceback.format_exc()
        print(label,r['error'][-200:])
    finally:
        r.update(attempts=o.calls,seconds=time.perf_counter()-t,peak_process_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        save_json(p/'data.json',r)
        rep.close()
    print(label,o.calls,round(r['seconds'],2),flush=True)

def reference(r,ev,x,ch):
    label=r['label']
    e,g=ev(x)
    Q=ch.Q
    def probe(u,h):
        a,b=ev(x+(h*u).reshape(x.shape))
        c,d=ev(x-(h*u).reshape(x.shape))
        y=(b-d)/(2*h)
        return dict(direction=u,h=h,D1=(a-c)/(2*h),gu=g@u,D2=((a-e)+(c-e))/h**2,HVP=y,ugu=u@y,
                    cancellation_scale=np.finfo(float).eps*(abs(a)+abs(c)+2*abs(e))/h**2)
    if label.startswith(('Si','SN2')):
        z=np.zeros_like(x)
        if label.startswith('Si'):z[1]=x[1]-x[0];z[0]=-z[1]
        else:z[0]=x[-1]-x[-2];z[-2:]=-z[0]/2
        v=ch.internal.T@(ch.scale*z.ravel())
        u=Q@(v/norm(v))
        r.update(gnorm=norm(g),scans=[probe(u,h) for h in [.006,.003,.001]],Q=Q)
        return
    if label=='strain':
        x=x.copy()
        x[1,2]+=.18
        e,g=ev(x)
        r['off_center']=x.copy()
        ch=chart(x,ch.masses);Q=ch.Q
    if label in ('H2','NH3','TS','W','DFT','WT','DW','XT'):
        c=json.loads((raw/('Q01' if label in ('DFT','WT','DW','XT') else 'P01')/label/'run.adts/run.results/r314/result.json').read_text())['certificate']
        u=np.array(c['cartesian_modes'])[:,0]
        r['scans']=[probe(u,h) for h in [.006,.003,.003/np.sqrt(2),.001,.0005]]
        if Q.shape[1]>1:
            v=np.arange(1,Q.shape[1]+1,dtype=float)
            r['mixed']=probe(Q@(v/norm(v)),.0011)
    h=.0008
    full=label in ('H2','NH3','strain')
    D=np.eye(x.size) if full else Q
    A=np.column_stack([probe(u,h)['HVP'] for u in D.T])
    B=Q.T@A@Q if full else Q.T@A
    r.update(h=h,Q=Q,gnorm=norm(g),full=full,columns=A,raw=B,H=(B+B.T)/2,asym=norm(B-B.T,2))
    if full:
        r['ward']=analyze_cartesian(ch,A,g.reshape(x.shape))
    if label=='H2':
        u=np.array([0.,0.,0.,0.,0.,1.])
        radial=[probe(u,t) for t in [.002,.001]]
        k=(4*radial[1]['ugu']-radial[0]['ugu'])/3
        r.update(radial=radial,k=k,isotopes={})
        for key,mm in dict(HH=[1.00782503223]*2,HD=[1.00782503223,2.01410177812],DD=[2.01410177812]*2,idealHH=[1.,1.],idealDD=[2.,2.]).items():
            b=chart(x,mm);mu=1/sum(1/np.array(mm))
            r['isotopes'][key]=dict(m=mm,mu=mu,radial_cm=signed_cm(k/mu),cart_cm=analyze_cartesian(b,A,g.reshape(x.shape))['frequencies_cm1'][0])

def noise(r,ev,x,ch):
    e,g=ev(x)
    r['gn']=norm(g)
    for h in (.003,-.003):ev(x+h*ch.Q[:,0].reshape(x.shape))

if __name__=='__main__':
    for n in ('H2','strain','NH3','TS','W'):
        examine(n,inp('H2' if n=='strain' else n,'ENGRAD'),reference)
    for tag,s in [('one',inp('NH3').replace('nprocs 2','nprocs 1')),('chol',inp('NH3').replace('1e-10','1e-12')),('adaptive',inp('NH3',extra='AdaptiveSCF'))]:
        examine(tag,s,noise)
