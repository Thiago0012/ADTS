"""Run native launcher bodies, serial, shared JIT but separate disks and reports."""
import contextlib, json, os, sys, time, traceback, resource
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
engine=here.parents[1]/'engine'/'R12'
sys.path.insert(0,str(engine))
import run_r314 as native, run_sc01 as old
raw=Path(os.environ['LAB'])/'raw'
def inp(name,task='FREQ',extra='',h=.003,budget=110):
    xyz=(here/'seed'/(name+'.xyz')).read_text().splitlines()[2:]
    solvent=' ADTS-SOLV(Water-GC2)' if name in ('W','WT') else ''
    return f"""! HF STO-3G {task} GridLebedev{solvent} {extra}
%pal
 nprocs 2
end
%maxcore 500
%resources
 budget {budget}
 block 256
end
%scf
 chol_tol 1e-10
end
%geom
 geom_maxiter 25
 gtol 1e-5
 hess_step {h}
end
* xyz 0 1
"""+'\n'.join(xyz)+'\n*\n'
def job(label,s,legacy=False,resume=''):
    p=raw/label
    p.mkdir(exist_ok=bool(resume),parents=True)
    f=p/'run.inp'
    if resume:assert s==f.read_text()
    else:f.write_text(s)
    drv,launch=(old.base,old) if legacy else (native.driver,native)
    for arg in ['plan','resume' if resume else 'run']:
        sys.argv=[launch.__file__,str(f)]+(['--'+arg] if arg!='run' else [])
        t=time.perf_counter()
        with open(p/(resume+arg+'.log'),'w') as log,contextlib.redirect_stdout(log),contextlib.redirect_stderr(log):
            try:rc=drv.main(launch.Oracle,launch.Report,launch.VERSION,launch.VERSION)
            except Exception:
                traceback.print_exc();rc=2
        metrics=dict(exit_code=rc,wall=time.perf_counter()-t,peak_process_KiB=resource.getrusage(0).ru_maxrss,bytes=sum(j.stat().st_size for j in p.rglob('*') if j.is_file()))
        (p/(resume+arg+'.json')).write_text(json.dumps(metrics))
        if rc:break
    print(label,arg,rc,round(metrics['wall'],3),flush=True)
    return p
if __name__=='__main__':
    for name in ['H2','NH3','W']:
        for task in ['SP','ENGRAD']:
            for l in [True,False]:
                job('G0/'+name+'_'+task+('_SC01' if l else '_P01'),inp(name,task),l)
