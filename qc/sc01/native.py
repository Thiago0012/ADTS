"""Targeted qualification through the native SC01 Oracle. New folders only."""
import sys, json, resource, time, shutil, hashlib
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
from threadpoolctl import threadpool_limits
from numba import set_num_threads

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/'engine/R12'))
import run_r30 as driver
from run_sc01 import Oracle, Report

KEYS = ('charge','mult','method','ax','omega','unrestricted','dielectric','surface_n',
        'surface_scheme','surface_width','surface_gamma','nonpolar','radii','chol_tol',
        'solver','maxiter','scf_mode','grid_cache','stability_check','adjoint_mode',
        'derivative_budget','fixed_pivots','dispersion','dispersion_s6','dispersion_atm')
Q = Rotation.from_rotvec(np.deg2rad(37)*np.array([1.,2.,3.])/np.sqrt(14)).as_matrix()
P = {3:[0,2,1], 4:[0,2,3,1], 9:[0,7,8,5,6,3,4,1,2], 6:[0,2,1,3,5,4]}


def run(case, mode, root):
    path = HERE/'inputs'/(case+'.inp')
    d = driver.parse(path)
    Oracle.resolve_profile(d)
    x = np.array(d['geometry'])
    els = d['elements']
    n = len(x)
    perm = np.array(P[n] if mode == 'perm' else range(n))
    x = x[perm]
    assert [els[i] for i in perm] == els
    folder = root/(case+'__'+mode)
    folder.mkdir(parents=True,exist_ok=False)
    wd = folder/'work'
    wd.mkdir()
    scratch = folder/'scratch'
    scratch.mkdir()
    shutil.copyfile(path,folder/'input.inp')
    res = driver.JobResources(d['memory_mib'],scratch,d['block'])
    plan = driver.resource_plan(driver.plan(d,res),d)
    if not plan['plan_passed']:
        raise MemoryError(plan['plan_failures'])
    assert d['threads'] == 2
    set_num_threads(2)
    report = Report(folder,case,els,False,'NORMAL')
    res.reporter = report.event
    cfg = {k:d[k] for k in KEYS}
    cfg.update(name=d['basis'],grid=tuple(d['grid']),res=res)
    if mode == 'rot':
        x = x@Q.T+np.array([1.,2.,3.])
    start = x.copy()
    if mode == 'path':
        start[1,0] += .07
    cfg.update(initial_geometry=start)
    o = Oracle(els,cfg,wd,30,report)
    record = dict(case=case,mode=mode,method=d['method'],basis=d['basis'],grid=d['surface_n'],
                  elements=els,order=perm.tolist(),start_bohr=start.tolist(),pid=o.pid,
                  frame=o.frame.metadata() if o.frame else None,plan=plan,results=[])
    def ev(label,y,grad=True):
        t = time.perf_counter()
        if grad:
            e,g = o.eg(y)
        else:
            e = o.energy(y)['E']
        wall = time.perf_counter()-t
        a = dict(label=label,x=y.tolist(),E=e,wall_s=wall,
                 RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        if grad:
            a['g'] = g.tolist()
        record['results'].append(a)
        record.update(calls=o.calls,reused=o.reused)
        tmp=folder/'tmp.json'
        tmp.write_text(json.dumps(record,allow_nan=False,indent=1)+'\n')
        tmp.replace(folder/'data.json')
        print(case,mode,label,e,round(wall,3),flush=True)
    with threadpool_limits(2):
        if mode == 'path':
            ev('start',start)
        if mode == 'fd':
            ev('sp',x,False)
            directions = []
            v = np.zeros_like(x)
            v[1] = x[1]-x[0]
            v[0] = -v[1]
            directions.append(v)
            v = np.random.default_rng(314).normal(size=x.shape)
            directions.append(v-v.mean(0))
            for j,v in enumerate(directions):
                v /= np.linalg.norm(v)
                for h in (3.e-4,1.e-4):
                    for sign in (-1,1):
                        ev(f'{j}_{h}_{sign}',x+sign*h*v,False)
        else:
            ev('target',x)
        if mode == 'orig':
            e,g = o.eg(x)
            assert o.calls == 1
    report.close()
    if mode == 'orig' and case=='H2O_HF_590':
        rep = Report(folder,'resume',els,False,'NORMAL')
        res.reporter = rep.event
        o2 = Oracle(els,cfg,wd,30,rep)
        e2,g2 = o2.eg(x)
        assert o2.calls == 0 and o2.reused == 1 and e==e2 and np.array_equal(g,g2)
        rep.close()
        (folder/'resume_ok').touch()


if __name__ == '__main__':
    for case in sys.argv[2:]:
        k, modes = case.split(':')
        for mode in modes.split(','):
            run(k,mode,Path(sys.argv[1]))
