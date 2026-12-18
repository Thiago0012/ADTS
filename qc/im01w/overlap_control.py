"""Isolated S eigensolver ablation at the two failed SCF requests, no E/g insertion."""
import sys,os,json,types,inspect
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from numpy.linalg import norm
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'research/im01'))
from run import ResumeOracle,main,save_json,native
import engine_r28
raw=Path(os.environ['LAB'])/'raw'
case=sys.argv[1]
out=raw/(case+'_overlap')
sys.argv=['adts-im01',str(root/f'qc/im01w/inputs/{case}.inp'),'--out',str(out),'--resume-from',str(raw/case),'--replay-only']
if case=='SiH2O_path':sys.argv+=['--from-ts',str(raw/'SiH2O_nonplanar/ts.json')]
try:main()
except RuntimeError as ex:
    if not str(ex).startswith('no exact checkpoint'):raise
    tb=ex.__traceback__
    while tb.tb_next:tb=tb.tb_next
    assert tb.tb_frame.f_code is ResumeOracle.eg.__code__
    oracle=tb.tb_frame.f_locals['self']
    x=tb.tb_frame.f_locals['x'].copy()
else:raise AssertionError('No failed point')
expected=json.loads((raw/case/'run.logs/events.jsonl').read_text().strip().splitlines()[-1])
assert oracle.key(x)==expected['evaluation_id']
y,_=oracle.frame.evaluate(x)
cfg={k:v for k,v in oracle.cfg.items() if k in inspect.signature(engine_r28.scf).parameters}
assert cfg['method']=='hf' and cfg['surface_scheme']=='sc01' and cfg['scf_residual_tol']==1.e-11
data=dict(case=case,x_bohr=x,frame_bohr=y,key=oracle.key(x),reference=expected['data'],tests=[])
def solve(driver):
    first=True
    item=dict(driver_S=driver)
    def diagonal(A,*args,**kw):
        nonlocal first
        if not first:return eigh(A,*args,**kw)
        first=False
        vals,V=eigh(A,driver=driver)
        X=(V/np.sqrt(vals))@V.T
        item['metric_error']=norm(X.T@A@X-np.eye(len(A)))
        return vals,V
    core=engine_r28.scf
    # Private function namespace. All subsequent Fock diagonalizations use native defaults.
    alternative=types.FunctionType(core.__code__,dict(core.__globals__,eigh=diagonal),core.__name__,core.__defaults__,core.__closure__)
    res=native.driver.JobResources(1500,out,128)
    with native.driver.threadpool_limits(limits=1):
        try:a=alternative(oracle.els,y,res=res,**cfg)
        except RuntimeError as e:
            if 'SCF failed residual=' not in str(e):raise
            item.update(converged=False,failure=str(e))
        else:
            item.update(converged=True,E=a['E'],r=a['residual'],it=a['iterations'],surface=a['solvent_meta']['surface_residual'],
                        trace=a['density_trace'],gap=min(a['scf_control']['orbital_gaps_Eh']))
            assert item['r']<1.e-11 and item['gap']>0
    return item
for driver in ['evr','evd','ev']:
    data['tests'].append(solve(driver))
    save_json(out/'control.json',data)
    print(case,data['tests'][-1],flush=True)
