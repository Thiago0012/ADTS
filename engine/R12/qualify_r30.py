"""Fail-closed sampled preflight with evaluation limits and durable progress."""
import bootstrap_r12
import argparse, json, os, tempfile, signal, time
from pathlib import Path
import numpy as np
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from contract_r30 import parse,validate_gradient,resource_plan
from energy_r28 import gradient,specification
from basis_r7 import Z
from resources_r12 import JobResources
from qualify_r29 import select, PROFILES
from audit_r29 import KEYS
from run_r30 import plan

def save(p,r):
    with tempfile.NamedTemporaryFile(mode='w',dir=p.parent,prefix=p.name+'.',delete=False) as f:
        temp=Path(f.name)
        try:json.dump(r,f,indent=2,allow_nan=False);f.write('\n');f.flush();os.fsync(f.fileno())
        except BaseException:temp.unlink(missing_ok=True);raise
    os.replace(temp,p)

def run(d,path,rotations=2,displacements=1,*,gradient_fn=gradient,schema="adts-r30-grid-qualification"):
    x=np.asarray(d['geometry']);els=d['elements'];spec=specification(d['method'],d['ax'],d['dispersion'],d['dispersion_s6'],d['dispersion_atm'],d['omega'])
    required=len(PROFILES)*(rotations+1)*(displacements+1)
    if path.exists() or path.is_symlink():raise FileExistsError('Choose a fresh report path')
    if not path.parent.is_dir():raise ValueError('Output parent directory must exist')
    # Exclusive initial creation: never overwrite an existing report.
    report=dict(schema=schema,status='incomplete',model=spec,basis=d['basis'],budget=d['budget'],required_evaluations=required,evaluations=[],input_hashes=d['files'],geometry_bohr=x.tolist(),cavity=d['solvation'])
    with path.open('x') as f:json.dump(report,f,indent=2)
    try:
        if not 2<=rotations<=4 or not 0<=displacements<=2:raise ValueError('Use 2-4 rotations, 0-2 displacements')
        if d['method']=='hf':raise ValueError('Grid qualification applies to DFT')
        if d['derivative_budget']!=0:raise ValueError('Qualification requires unscreened analytic derivatives')
        if required>d['budget']:raise RuntimeError('Qualification evaluation budget insufficient before execution')
        set_num_threads(d['threads']);scratch=Path(os.environ.get('ADTS_SCRATCH',str(path.parent))).resolve()
        with tempfile.TemporaryDirectory(prefix='adts_qual_',dir=scratch) as t,threadpool_limits(limits=d['threads']):
            res=JobResources(d['memory_mib'],Path(t),d['block']);kw={k:d[k] for k in KEYS};kw.update(name=d['basis'],res=res)
            # Estimate the highest grid with gradient work, not just the task in input.
            dd=dict(d,grid=list(PROFILES[-1]),task='engrad');pl=resource_plan(plan(dd,res),dd);report['plan']=pl;save(path,report)
            if not pl['plan_passed']:raise MemoryError('Qualification plan failed: '+str(pl['plan_failures']))
            def evaluate(e,y,**settings):
                if len(report['evaluations'])>=d['budget']:raise RuntimeError('Qualification budget exhausted')
                start=time.monotonic();r,g=gradient_fn(e,y,**settings)
                validate_gradient(r,g,y.shape,sum(Z[a] for a in e)-d['charge'],spec)
                report['evaluations'].append(dict(grid=list(settings['grid']),geometry_bohr=y.tolist(),E=float(r['E']),gradient=g.tolist(),seconds=time.monotonic()-start));save(path,report)
                print('Qualification E/g',len(report['evaluations']),'/',required,flush=True)
                return r,g
            result=select(els,x,kw,rotations=rotations,displacements=displacements,evaluator=evaluate)
            report.update(result);save(path,report)
        return 0 if report['selected_grid'] else 2
    except (Exception,KeyboardInterrupt) as exc:
        report.update(status='incomplete',error=repr(exc));save(path,report);print('ADTS QUALIFICATION INCOMPLETE:',exc);return 2

def main(run_fn=run):
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input');p.add_argument('--output',required=True);p.add_argument('--rotations',type=int,default=2);p.add_argument('--displacements',type=int,default=1);a=p.parse_args()
    signal.signal(signal.SIGTERM,lambda *args: (_ for _ in ()).throw(KeyboardInterrupt('SIGTERM')))
    try:return run_fn(parse(a.input),Path(a.output),a.rotations,a.displacements)
    except (ValueError,RuntimeError,OSError,MemoryError) as e:print('ADTS QUALIFICATION REJECTED:',e);return 2
if __name__=='__main__':raise SystemExit(main())
