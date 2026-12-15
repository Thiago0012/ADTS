"""R27.1 local TS contract; research controls remain in the R27 driver."""
import bootstrap_r12
import math, shlex
import numpy as np
from input_r27 import parse as previous_parse
TASKS=('sp','engrad','opt','freq','optts','connect','optts-connect','plan')
NUCLEAR=('opt','optts','connect','optts-connect','freq')
def parse(p):
    d=previous_parse(p)
    if d['task'] not in TASKS:
        raise ValueError('ADTSSEARCH is legacy research; standard driver supports local OPTTS. BFE/APR not implemented.')
    if d['surrogate'] or d['mode_directions']!=0 or d['branch_integrator']!='ab2' or d['branch_step']!=.12 or d['branch_displacement']!=.10 or d['path_agreement_tol']!=.02:
        raise ValueError('Experimental controls belong to adts-r27; standard profile fixes local algorithm and AB2 verification')
    if d['task'] in NUCLEAR and d['method']=='lc-lda-pbec':
        raise ValueError('LC experimental: only SP/ENGRAD/PLAN until LR pivot continuity is qualified; use HF/PBE/PBE0 for nuclear search')
    if d['task'] in NUCLEAR and d['scf_mode']=='legacy':
        raise ValueError('Standard nuclear calculations require adaptive or second-order SCF')
    x=np.asarray(d['geometry'],float)
    if len(x)>1:
        i,j=np.tril_indices(len(x),-1)
        if np.min(np.linalg.norm(x[i]-x[j],axis=1))<.35:raise ValueError('Near nuclear collision (<0.35 bohr)')
    with open(p) as f:lines=[shlex.split(line,comments=True) for line in f]
    explicit=any(a and (a[0].lower()=='%grid' or (a[0]=='!' and any(v.lower() in ('gridlebedev','gridlebedevtight') for v in a))) for a in lines)
    ignored={'surrogate','mode_directions','branch_integrator','branch_step','branch_displacement','path_agreement_tol','fd_step'}
    # Reject explicitly supplied nonstandard or unused geometry controls.
    block=None; settings=set()
    for a in lines:
        if not a:continue
        k=a[0].lower()
        if k=='%geom':block='geom'
        elif k=='end':block=None
        elif block=='geom':settings.add(k)
    if settings & ignored:raise ValueError('Nonstandard/unused geometry controls: '+', '.join(sorted(settings & ignored)))
    if 'branch_maxiter' not in settings:d['branch_maxiter']=160
    if d['method']!='hf' and not explicit:d['grid']=[100,65,1]
    d['standard_profile']='R27.1-local-v1'
    return d

def saddle_status(c,gtol,success=True):
    if not success or not c.get('stationary') or c.get('kind')!='index1' or c.get('index')!=1 or c.get('near_zero')!=0 or c.get('certification')!='independent_numerical_hessian':return 'saddle_not_confirmed'
    gn=c.get('gradient_norm',math.inf);w=np.asarray(c.get('eigenvalues',[]),float)
    if not math.isfinite(gn) or gn>gtol or not len(w) or not np.isfinite(w).all() or np.count_nonzero(w<0)!=1:return 'saddle_not_confirmed'
    return 'index1_nuclear'


def doctor():
    import bootstrap_r12
    import contextlib,io,json
    from doctor_r22 import main
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf):main()
    r=json.loads(buf.getvalue());r.update(version='0.39.1',standard_profile='R27.1-local-v1',runtime_probe_origin='R22 read-only runtime checks')
    print(json.dumps(r,indent=2))

if __name__=='__main__':doctor()
