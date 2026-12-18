"""Fresh, isolated native E and E/g probes. Coordinates in bohr, energies in Eh."""
import os,sys,time,json,resource,hashlib,traceback
from pathlib import Path
import numpy as np
from numpy.linalg import norm
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(root/'engine/R12'))
import run_r314 as native
from engine_r28 import scf
from gradient_r28 import gradient
from scf_control_r17 import OrbitalMemory
native.driver.set_num_threads(1)
work=Path(os.environ.get('FAST','/dev/shm/r315'))
work.mkdir(exist_ok=True,parents=True)
code=hashlib.sha256()
for p in sorted((root/'engine').glob('R*/*.py')):
    code.update(p.relative_to(root).as_posix().encode()+p.read_bytes())
engine=code.hexdigest()
base=dict(method='hf',name='sto-3g',screen=1e-10,eri='packed',chol_tol=1e-10,
          scf_mode='adaptive',scf_residual_tol=1e-11,eri_backend='r312',maxiter=160,
          grid=(75,41,1),overlap_driver='evd',charge=0,mult=1)
aqueous=dict(dielectric=78.4,surface_n=590,surface_scheme='sc01')
def read(case):
    files={'H2O':'sc01/inputs/H2O_HF_590.inp','SN2':'sc01/inputs/SN2_HF_974.inp',
           **{k:'im01/inputs/'+k+'.xyz' for k in ['NH3','cis','trans']}}
    simple={'H2':'H 0 0 0;H .74 0 0','HCN':'C 0 0 0;N 1.16 0 0;H -1.065 0 0',
            'HNC':'C 0 0 0;N 1.17 0 0;H 2.17 0 0','AlOH':'Al 0 0 0;O 1.68 0 0;H 2.64 0 0',
            'HAlO':'Al 0 0 0;O 1.63 0 0;H -1.6 0 0'}
    if case in simple:lines=simple[case].split(';');q=0
    else:
        p=root/'qc'/files.get(case,'im01w/inputs/'+case+'.inp')
        s=p.read_text().splitlines()
        if p.suffix=='.xyz':lines=s[2:];q=0
        else:
            i=next(j for j,v in enumerate(s) if v.startswith('* xyz '))
            lines=s[i+1:s.index('*',i+1)];q=int(s[i].split()[2])
    a=[v.split() for v in lines]
    return [v[0] for v in a],np.array([v[1:4] for v in a],float)/.529177210903,q

def dump(p,d):
    t=p.with_suffix('.tmp')
    t.write_text(json.dumps(d,default=lambda a:a.tolist(),allow_nan=False)+'\n')
    t.replace(p)

def point(folder,label,els,x,cfg,eg=True,seed=None,remember=None):
    folder.mkdir(exist_ok=True,parents=True)
    path=folder/(label+'.json')
    conf=dict(base,**cfg)
    r=dict(els=els,x=x,settings=conf,engine=engine,eg=eg,threads=native.driver.get_num_threads() if hasattr(native.driver,'get_num_threads') else __import__('numba').get_num_threads(),seed=None if seed is None else seed[0])
    key=hashlib.sha256(json.dumps(r,default=lambda a:a.tolist(),sort_keys=True).encode()).hexdigest()
    if path.exists() and remember is None:
        d=json.loads(path.read_text())
        if key!=d['id']:raise RuntimeError('stale protocol: '+label)
        return d
    events=[]
    def report(stage,**kw):
        if stage in ('SCF_ITERATION','SCF_GUESS','SCF_COLD_FALLBACK','OVERLAP_METRIC','SCF_GUESS_REJECTED'):
            events.append([stage,kw])
        if stage=='SCF_CONVERGED':r['scf_s']=time.perf_counter()-start
    def density(out,P):r.update(P=P)
    res=native.driver.JobResources(1500,work,128,report)
    start=time.perf_counter()
    try:
        extra=dict(res=res,on_orbitals=remember,orbital_seed=seed)
        if eg:
            out,g=gradient(els,x,on_scf=density,**conf,**extra)
            r.update(g=g)
        else:out=scf(els,x,**conf,**extra)
        r.update(out=out)
    except Exception:
        r['error']=traceback.format_exc()
    r.update(id=key,elapsed=time.perf_counter()-start,peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,events=events)
    if path.exists():path=folder/(label+'.restart.'+str(time.time_ns())+'.json')
    dump(path,r)
    print(label,round(r['elapsed'],3),r.get('out',{}).get('iterations'),r.get('out',{}).get('E'),r.get('error','').strip().split('\n')[-1][:150],flush=True)
    return r

def rejected():
    folder=work/'failed_points'
    for case in ['cis','SiH2O_path']:
        c=json.loads((here/'inputs'/(case+'.json')).read_text())
        x=np.array(c['frame_bohr']);prior=np.array(c['prior'])
        for dr in ['evr','evd','ev']:
            label=case+'_'+dr
            if (folder/(label+'_warm.json')).exists():continue
            def call(tag,y,**kw):
                return point(folder,label+'_'+tag,read(case)[0] if case!='cis' else ['O','O','H','H'],y,
                             dict(aqueous,overlap_driver=dr),**kw)
            call('cold',x)
            mem=OrbitalMemory()
            call('prior',prior,eg=False,remember=mem.remember)
            if mem.nearest(x) is not None:call('warm',x,seed=mem.nearest(x))

def matrix():
    folder=work/'matrix'
    for case in 'H2 NH3 H2O HCN HNC AlOH HAlO cis trans SiH2O SN2 SiOH4_590 SiOAl SiOAl_anion SiOSi'.split():
        e,x,q=read(case)
        for dr in ['evr','evd','ev']:
            point(folder,case+'_'+dr,e,x,dict(charge=q,overlap_driver=dr,stability_check=case in ('H2','NH3','H2O')))
    for case in ['H2O','NH3']:
        e,x,q=read(case)
        for method,basis in [('pbe','sto-3g'),('pbe0','sto-3g'),('hf','6-31+g(d,p)-6d')]:
            for dr in ['evr','evd','ev']:
                point(folder,case+'_'+method+'_'+dr,e,x,dict(overlap_driver=dr,method=method,name=basis))
def benchmark():
    for j in range(4):
        for i in range(3):
            dr=['evr','evd','ev'][(i+j)%3]
            e,x,_=read('NH3')
            point(work/'timing',str(j)+'_'+dr,e,x,dict(overlap_driver=dr))
    native.driver.set_num_threads(2)
    point(work/'timing','threads2',e,x,{})
    native.driver.set_num_threads(1)

if __name__=='__main__':
    for cmd in sys.argv[1:]:
        {'reject':rejected,'matrix':matrix,'bench':benchmark}[cmd]()
