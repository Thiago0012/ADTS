"""Fixed-geometry SC01 tests on IM01 structures, no TS certification."""
import os,json,time,resource,sys
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'research/im01'))
from run import native, ResumeOracle, KEYS, Session, save_json
raw=Path(os.environ['LAB'])/'raw'
inp=root/'qc/im01w/inputs'
modes=json.loads((root/'qc/im01/results/IM01_SiOH4_modes.json').read_text())
def run(n):
    p=raw/f'SiOH4_{n}';p.mkdir(exist_ok=True)
    f=inp/f'SiOH4_{n}.inp';d=native.driver.parse(f);native.Oracle.resolve_profile(d)
    x=np.array(modes['geometry_bohr'])
    assert np.max(abs(x-d['geometry']))<1.e-8
    els=d['elements'];m=np.array(modes['masses_u']);v=np.array(modes['cartesian_modes'])[:,0].reshape(-1,3)
    v=v/np.sqrt(np.sum(m[:,None]*v*v))
    res=native.driver.JobResources(d['memory_mib'],p,d['block'])
    plan=native.driver.resource_plan(native.driver.plan(d,res),d)
    save_json(p/'plan.json',plan)
    assert plan['plan_passed'] and d['surface_n']==n
    cfg={k:d[k] for k in KEYS}
    cfg.update(name=d['basis'],grid=tuple(d['grid']),res=res,initial_geometry=x.copy())
    rep=native.Report(p,'run',els,False,'NORMAL');res.reporter=rep.event
    native.driver.set_num_threads(d['threads'])
    o=ResumeOracle(els,cfg,p,d['budget'],rep);o.sources([],False)
    s=Session(o,m,budget=d['budget'])
    out=dict(protocol=s.pid,grid=n,vector=v,geometry=x,points=[],status='partial')
    try:
        with native.driver.threadpool_limits(limits=1):
            for t in ([0.,.003,-.003,.0015,-.0015] if n==590 else [0.]):
                start=time.monotonic()
                e,g=s.eg(x+t*v)
                entry=dict(t=t,E=e,gradient=g,norm=np.linalg.norm(g),slope=np.sum(g*v),seconds=time.monotonic()-start)
                out['points'].append(entry);save_json(p/'data.json',out)
                print(n,t,e,entry['norm'],entry['slope'],entry['seconds'],flush=True)
        out['comparison']=[]
        for j in range(1,len(out['points']),2):
            c,a,b=[out['points'][i] for i in (0,j,j+1)];h=a['t']
            out['comparison'].append(dict(h=h,first_fd=(a['E']-b['E'])/(2*h),first_error=(a['E']-b['E'])/(2*h)-c['slope'],k_E=((a['E']-c['E'])+(b['E']-c['E']))/h**2,k_g=(a['slope']-b['slope'])/(2*h)))
        out.update(status='vertical',accounting=s.accounting(),peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        save_json(p/'data.json',out)
    finally:rep.close()
if __name__=='__main__':
    for i in sys.argv[1:]:run(int(i))
