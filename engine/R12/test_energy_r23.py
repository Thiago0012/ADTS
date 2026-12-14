"""Development regression, not independent electronic-structure validation."""
import bootstrap_r12
import json, tempfile
import numpy as np
from pathlib import Path
from engine_r23 import scf
from gradient_r20 import gradient as old_grad
from gradient_r23 import gradient
from energy_r23 import ledger, model, TERMS
from resources_r12 import JobResources
from numba import set_num_threads
from threadpoolctl import threadpool_limits

def run():
    set_num_threads(2)
    cases=[]
    with tempfile.TemporaryDirectory() as tmp, threadpool_limits(limits=2):
        res=JobResources(512,Path(tmp),64)
        x=np.array([[0.,0.,0.],[0.,0.,1.4]])
        for method,ax,dielectric in [('hf',.25,None),('pbe',.25,None),('pbe0',.25,None),('pbe0',.4,None),('pbe0',.25,78.4)]:
            kw=dict(method=method,ax=ax,dielectric=dielectric,surface_n=26,grid=(30,12,24),name='sto-3g',chol_tol=1e-10,res=res)
            a,ga=old_grad(('H','H'),x,**kw); b,gb=gradient(('H','H'),x,**kw)
            h=1e-3; e=[]
            for sign in (-1,1):
                xx=x.copy();xx[1,2]+=sign*h;e.append(scf(('H','H'),xx,**kw)['E'])
            fd=(e[1]-e[0])/(2*h)
            rec=dict(model=b['energy_ledger']['model']['label'],dielectric=dielectric,E=b['E'],energy_difference_Eh=abs(a['E']-b['E']),gradient_max_difference=float(np.max(abs(ga-gb))),closure=abs(b['energy_ledger']['closure_error']),directional_fd_error=abs(fd-gb[1,2]),terms=b['energy_ledger']['terms'])
            assert rec['energy_difference_Eh']<1e-10 and rec['gradient_max_difference']<1e-8 and rec['closure']<1e-10 and rec['directional_fd_error']<2e-6,rec
            cases.append(rec); print(json.dumps(rec),flush=True)
    rejects=0
    for terms,total in [({},0),({k:float('nan') for k in TERMS},0),({k:0. for k in TERMS},1.),({k:1. if k=='dispersion' else 0. for k in TERMS},1.)]:
        try:ledger(terms,total,model('hf'))
        except (ValueError,RuntimeError):rejects+=1
    assert rejects==4
    return dict(scope='R20 internal regression and finite differences; H2 STO-3G; no external accuracy certification',cases=cases,rejected_invalid_ledgers=rejects,passed=True)
if __name__=='__main__':
    result=run(); print('RESULT_JSON='+json.dumps(result),flush=True)
