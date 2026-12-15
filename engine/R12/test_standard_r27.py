"""Contract regression: no claim of electronic or chemical validation."""
import bootstrap_r12
from pathlib import Path
from tempfile import TemporaryDirectory
import json, copy
from standard_r27 import parse,saddle_status
from energy_r27 import specification
BASE='! HF STO-3G OPTTS\n* xyz 0 1\nN 0 0 .01\nH 1 0 0\nH -.5 .866 0\nH -.5 -.866 0\n*\n'

def main():
    checks={}
    with TemporaryDirectory() as tmp:
        p=Path(tmp)/'test.inp'
        def get(text):p.write_text(text);return parse(p)
        def reject(text):
            try:get(text)
            except ValueError:return True
            raise AssertionError('Invalid input accepted: '+text)
        d=get(BASE);checks['single_algorithm']=d['standard_profile']=='R27.1-local-v1' and not d['surrogate'] and d['mode_directions']==0
        checks['standard_branch_budget']=d['branch_maxiter']==160
        checks['fixed_default_grid']=get(BASE.replace('HF','PBE0'))['grid']==[100,65,1]
        checks['explicit_grid_preserved']=get(BASE.replace('OPTTS','OPTTS GridLebedev'))['grid']==[75,41,1]
        checks['surrogate_rejected']=reject(BASE+'%geom\n surrogate true\nend\n')
        checks['ignored_control_rejected']=reject(BASE+'%geom\n branch_step .12\nend\n')
        checks['ignored_fd_rejected']=reject(BASE+'%geom\n fd_step .001\nend\n')
        checks['LC_search_rejected']=reject(BASE.replace('HF','LC-LDA-PBEC'))
        checks['LC_engrad_allowed']=get(BASE.replace('HF','LC-LDA-PBEC').replace('OPTTS','ENGRAD'))['task']=='engrad'
        checks['collision_rejected']=reject(BASE.replace('H 1 0 0','H 0 0 .01'))
    c=dict(kind='index1',index=1,stationary=True,near_zero=0,gradient_norm=1e-6,certification='independent_numerical_hessian',eigenvalues=[-1.,2.,3.])
    checks['valid_saddle']=saddle_status(c,1e-5)=='index1_nuclear'
    for label,change in [('wrong_index',dict(index=2)),('unconfirmed',dict(stationary=False)),('nan',dict(gradient_norm=float('nan'))),('near_zero',dict(near_zero=1)),('no_hessian',dict(certification='approximate')),('inconsistent_spectrum',dict(eigenvalues=[-1.,-2.,3.]))]:
        checks[label+'_rejected']=saddle_status(dict(c,**change),1e-5)=='saddle_not_confirmed'
    checks['optimizer_failure_rejected']=saddle_status(c,1e-5,False)=='saddle_not_confirmed'
    # Unsupported dependency may be available elsewhere: no success claim without execution.
    try:specification('pbe',dispersion='d3zero');d3='available_not_tested'
    except RuntimeError as e:d3=str(e);checks['D3_no_silent_fallback']='no fallback' in d3
    assert all(checks.values()),checks
    print(json.dumps(dict(checks=checks,passed=sum(checks.values()),total=len(checks),d3=d3),indent=2))
if __name__=='__main__':main()
