"""Three-point SC01 consistency check along IM01 bridge direction. No TS search."""
from screen import *
from integrated_r314 import chart
import time
p=raw/'SiOSi_350'
p.mkdir(exist_ok=True)
d=native.driver.parse(inp/'SiOSi_350.inp');native.Oracle.resolve_profile(d)
x=np.array(d['geometry']);els=d['elements'];m=np.array([native.driver.MASS[e] for e in els])
res=native.driver.JobResources(d['memory_mib'],p,d['block'])
plan=native.driver.resource_plan(native.driver.plan(d,res),d)
save_json(p/'plan.json',plan)
assert plan['plan_passed'] and plan['solvent_solver_planned']=='dense' and plan['solvent_cached_matrix_bytes']>0
assert d['surface_n']==350 and len(x)==18
cfg={k:d[k] for k in KEYS}
cfg.update(name=d['basis'],grid=tuple(d['grid']),res=res,initial_geometry=x.copy())
rep=native.Report(p,'run',els,False,'NORMAL');res.reporter=rep.event
native.driver.set_num_threads(1)
o=ResumeOracle(els,cfg,p,d['budget'],rep);o.sources([],False)
s=Session(o,m,budget=d['budget'])
delta=np.zeros_like(x);delta[2]=[.42,0.,0.];delta[9:]=[-.18,-.15,0.];delta[10:12]=[.27,-.12,0.]
ch=chart(x,m);q=ch.Q.T@((delta/.529177210903).ravel()*ch.scale**2)
v=(ch.Q@(q/np.linalg.norm(q))).reshape(x.shape)
out=dict(protocol=s.pid,grid=350,geometry=x,vector=v,points=[],status='partial')
h=.0015
try:
    with native.driver.threadpool_limits(limits=1):
        for t in (0.,h,-h):
            start=time.monotonic()
            e,g=s.eg(x+t*v)
            row=dict(t=t,E=e,gradient=g,norm=np.linalg.norm(g),slope=np.sum(g*v),seconds=time.monotonic()-start)
            out['points'].append(row);save_json(p/'data.json',out)
            print(t,e,row['norm'],row['slope'],row['seconds'],flush=True)
    c,a,b=out['points']
    out.update(status='direction_only',accounting=s.accounting(),peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               first_error=(a['E']-b['E'])/(2*h)-c['slope'],k_E=((a['E']-c['E'])+(b['E']-c['E']))/h**2,k_g=(a['slope']-b['slope'])/(2*h))
    save_json(p/'data.json',out)
finally:rep.close()
