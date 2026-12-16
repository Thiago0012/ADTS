"""Same-process warm control. Retain identical settings except the tested profile."""
from native import *
from oracle_r312 import Oracle as Baseline
from run_r312 import Report as BaseReport


def bench(root):
    k='Si_HF_974'
    path=HERE/'inputs'/(k+'.inp')
    d=driver.parse(path)
    set_num_threads(d['threads'])
    root.mkdir(exist_ok=False)
    shutil.copyfile(path,root/path.name)
    rows=[]
    with threadpool_limits(2):
        for j in range(4):
            for v in (['r312','SC01'] if j%2==0 else ['SC01','r312']):
                directory=root/f'{v}_{j}'
                directory.mkdir()
                wd=directory/'work'
                wd.mkdir()
                scratch=directory/'scratch'
                scratch.mkdir()
                res=driver.JobResources(d['memory_mib'],scratch,d['block'])
                plan=driver.resource_plan(driver.plan(d,res),d)
                assert plan['plan_passed']
                cfg={key:d[key] for key in KEYS}
                cfg.update(name=d['basis'],grid=tuple(d['grid']),res=res)
                x=np.asarray(d['geometry'])
                if v=='SC01':
                    cfg.update(initial_geometry=x.copy())
                rep=(Report if v=='SC01' else BaseReport)(directory,k,d['elements'],False,'NORMAL')
                res.reporter=rep.event
                oracle=(Oracle if v=='SC01' else Baseline)(d['elements'],cfg,wd,30,rep)
                start=time.perf_counter()
                e,g=oracle.eg(x)
                dt=time.perf_counter()-start
                rep.close()
                assert oracle.calls==1 and oracle.reused==0
                rows.append(dict(version=v,repeat=j,elapsed=dt,E=e,g=g.tolist(),
                                 RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
                print(j,v,dt,e,flush=True)
                (root/'cost.json').write_text(json.dumps(rows,indent=1)+'\n')


if __name__=='__main__':
    bench(Path(sys.argv[1])/'bench')
