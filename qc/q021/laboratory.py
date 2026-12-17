"""Serial native E/g jobs, sealed disk replay, no edited engine files.
Run with LAB pointing to a writable lab, OLD to verified Q02 raw archives.
"""
from common import *
from reference import KEYS
from molecular import recover,transport,exchange
from integrated_r314 import connection
import shutil,traceback,fcntl,dataclasses
driver=native.driver
tagref=os.environ.get('SN2_REF','Cl')
cl=raw/f'G2/{tagref}.adts'
clcache=cl/f'.adts_work/{tagref}/checkpoint'
labels=((0,4),(0,5))

class Measured(native.Oracle):
    def eg(self,x):
        k=self.key(x);dest=self.cache/(k+'.json')
        origin='local'
        if not dest.exists():
            for p in self.sources:
                src=p/dest.name
                if src.is_file():
                    self._record(src,k,x)
                    shutil.copy2(src,dest)
                    origin=str(p.relative_to(raw));break
            else:origin='fresh'
        t=time.perf_counter()
        if origin=='fresh':
            with (self.root/'attempts.txt').open('a') as f:f.write(k+'\n')
        e,g=super().eg(x)
        a=self._record(dest,k,x)['electronic']
        info=a['scf_control'];meta=a['eri_meta']
        row=dict(key=k,source=origin,E=e,g=norm(g),x=x.copy(),seconds=time.perf_counter()-t,
                 iterations=a['iterations'],fock=info['convergence_fock_calls'],residual=a['residual'],
                 overlap=info.get('occupied_overlap_fraction'),gap=min(info['orbital_gaps_Eh']),
                 rank=meta['rank'],pivot=ident(meta['pivots']),rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        self.measure.append(row)
        with (self.root/'evaluations.jsonl').open('a') as f:f.write(json.dumps(jsonable(row),allow_nan=False)+'\n')
        print(self.root.name,len(self.measure),origin,e,row['g'],round(row['seconds'],2),flush=True)
        return e,g

def prepare(p,file,cap,sources=()):
    d=driver.parse(file);native.Oracle.resolve_profile(d)
    els=d['elements'];x=np.array(d['geometry']);m=np.array([driver.MASS[e] for e in els])
    res=driver.JobResources(d['memory_mib'],p,d['block'])
    plan=driver.resource_plan(driver.plan(d,res),d)
    if not plan['plan_passed']:raise MemoryError(plan)
    rep=native.Report(p,'job',els,False,'NORMAL');res.reporter=rep.event
    driver.set_num_threads(d['threads'])
    cfg={k:d[k] for k in KEYS}
    cfg.update(name=d['basis'],grid=tuple(d['grid']),res=res,initial_geometry=x.copy())
    o=Measured(els,cfg,p,cap,rep)
    o.sources=sources;o.measure=[]
    return o,m,x,rep,plan

def inspect_mode(c):
    x=np.array(c['geometry_bohr'])
    m=np.array(c['masses_u'])
    if not spectrum_ok(c) or c['index']!=1 or c['gradient_norm']>1e-5 or c['unresolved']:
        return dict(qualified=False)
    d=exchange(x,np.array(c['unstable_mode']).reshape(-1,1),labels).ravel()
    return dict(qualified=bool(len(c['frequencies_cm1'])==12 and d[0]*d[1]<0),dr=d,dxi=d[0]-d[1])

def run(name,inp,policy,cap,action,sources=(),prefix=0):
    p=raw/name;p.mkdir(parents=True,exist_ok=True)
    with (lab/'molecular.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        file=p/'job.inp';result=p/'data.json'
        if result.exists():raise FileExistsError(str(result))
        if file.exists() and file.read_text()!=inp:raise ValueError('changed input')
        file.write_text(inp)
        o,m,x,rep,plan=prepare(p,file,cap-prefix,sources)
        s=Session(o,m,policy,cap-prefix)
        cfg=dict(policy=dataclasses.asdict(policy),cap=cap,prefix=prefix,pid=o.pid,input=sha(file),m=m,
                 modules={f.name:sha(f) for f in sorted((root/'research/q021').glob('*.py'))})
        if (p/'policy.json').exists() and read(p/'policy.json')!=jsonable(cfg):raise ValueError('policy mismatch')
        save_json(p/'policy.json',cfg)
        data=dict(**cfg,plan=plan,job=name,measure=o.measure,success=False)
        t=time.perf_counter()
        try:
            with threadpool_limits(limits=2):action(data,s,x)
        except Exception as ex:
            data.update(error=traceback.format_exc(),success=False,status=type(ex).__name__)
            print(data['error'],flush=True)
        finally:
            a=s.accounting()
            data.update(accounting=a,logical=prefix+s.calls,physical=o.calls,
                        seconds=time.perf_counter()-t,rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
            save_json(result,data);rep.close()
        print(name,data['status'],data['logical'],o.calls,flush=True)
        return data

def reference():
    return read(cl/f'{tagref}.results/r314/result.json')['certificate']

def sn2(tag,variant):
    c=reference()
    assert inspect_mode(c)['qualified']
    x=np.array(c['geometry_bohr'])
    a,b,r={'near':(.04,0,.30),'hold':(-.12,.037,.08),'trans':(0,.04,.3),'far':(.22,.07,.08)}[tag]
    U=np.array(c['cartesian_modes'])
    z=x+(U[:,:2]@np.array([a,b])).reshape(x.shape)
    inp=coords((raw/f'G2/{tagref}.inp').read_text(),z)
    def action(d,s,y):
        assert s.pid==c['protocol'] and np.array_equal(s.m,c['masses_u']) and norm(z-y)<1e-13
        B,sv=transport(np.array(c['projected_hessian']),np.array(c['chart_Q']),chart(y,s.m).Q,s.m)
        d.update(singular_values=sv,t=a,u=b)
        recover(s,y,s.native.els,B,variant,reserve=65,labels=labels,audit=d)
        if d['success']:
            d.update(identity=match(d['certificate'],c),chemical=inspect_mode(d['certificate']))
            d['target']=bool(d['identity']['passed'] and d['chemical']['qualified'])
    return run('G2/'+tag+'_'+variant,inp,Policy(radius=r,maxiter=35,min_pair_bohr=.35),
               165,action,[clcache,raw/('G2/'+tag+'_Q02/checkpoint')] if variant!='Q02' else [clcache])

def connect(cap):
    c=reference()
    assert inspect_mode(c)['qualified']
    def action(d,s,y):
        assert s.pid==c['protocol'] and np.array_equal(s.m,c['masses_u']) and np.array_equal(y,c['geometry_bohr'])
        r=connection(s,y)
        d.update(irc=r,status=r['status'],success=r['status']=='empirical_irc_agreement')
    return run('G4/IRC',(raw/f'G2/{tagref}.inp').read_text(),Policy(radius=.3,maxiter=35,min_pair_bohr=.35,
               irc_budget=cap,irc_integrator='trap_exp',monitor_every=12,max_steps=400),cap,action,[clcache])

if __name__=='__main__':
    if sys.argv[1]=='IRC':connect(int(sys.argv[2]))
    else:sn2(*sys.argv[1:])
