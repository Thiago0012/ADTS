import bootstrap_r12
import json,tempfile,time
from pathlib import Path
import numpy as np
from gradient_r11 import gradient as oldgradient
from engine_r11 import scf as oldscf
from gradient_r12 import gradient
from engine_r12 import scf
from resources_r7 import Resources
from oracle_r12 import Oracle
from report_r12 import Report
from search_r9 import ident
from threadpoolctl import threadpool_limits
from numba import set_num_threads
set_num_threads(2)
rng=np.random.default_rng(127);results={};target=Path(__file__).with_name('quantum_tests.json')
with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=2):
    res=Resources(650,td,64)
    for key,els,x,ch,name,method,solv in [('H2',['H','H'],[[0,0,0],[0,0,1.4]],0,'sto-3g','hf',None),('H2O',['O','H','H'],[[0,0,0],[1.43,0,1.1],[-1.43,0,1.1]],0,'sto-3g','pbe0',78.4),('OHminus',['O','H'],[[0,0,0],[0,0,1.85]],-1,'6-31+g(d,p)-6d','pbe0',78.4)]:
        x=np.asarray(x,float);kw=dict(charge=ch,mult=1,name=name,method=method,grid=(18,8,16),res=res,dielectric=solv,surface_n=50,chol_tol=1e-9);start=time.monotonic();print('BEGIN',key,flush=True)
        prev,g0=oldgradient(els,x,**kw);r,g=gradient(els,x,**kw);v=rng.normal(size=x.shape);v/=np.linalg.norm(v);h=.0005;fd=(scf(els,x+h*v,**kw)['E']-scf(els,x-h*v,**kw)['E'])/(2*h);rec=dict(old_E=prev['E'],new_E=r['E'],delta_E=abs(prev['E']-r['E']),max_gradient_difference=float(np.max(abs(g-g0))),fd_error=float(abs(fd-np.sum(g*v))),rank=r['eri_meta']['rank'],seconds=time.monotonic()-start);assert rec['delta_E']<1e-9 and rec['max_gradient_difference']<1e-8 and rec['fd_error']<1e-6,rec;results[key]=rec;target.write_text(json.dumps(results,indent=2));print(key,rec,flush=True)
    # Deliberate memory check failure AFTER a real converged SCF.
    work=Path(td)/'failure';work.mkdir();rep=Report(work,'failure',['H','H']);res=Resources(650,work/'scratch',64)
    orig=res.check
    def fail(n,label):
        if label=='Blocked Cholesky gradient work arrays':raise MemoryError('injected post-SCF test')
        orig(n,label)
    res.check=fail;kw=dict(res=res,name='sto-3g',charge=0,mult=1,method='hf',grid=(18,8,16));o=Oracle(['H','H'],kw,work,5,rep);x=np.array([[0.,0.,0.],[0.,0.,1.4]])
    try:o.eg(x);raise AssertionError('expected failure')
    except MemoryError:pass
    k=o.key(x);scf_record=work/'checkpoint'/(k+'.scf.json');assert scf_record.exists() and not (work/'checkpoint'/(k+'.json')).exists();assert 'FINAL SINGLE POINT ENERGY' in (work/'failure.out').read_text();assert (work/'failure.last_scf.xyz').exists();before=json.loads(scf_record.read_text())['E'];res.check=orig;e,g=o.eg(x);assert abs(e-before)<1e-12
    o2=Oracle(['H','H'],kw,work,5,rep);ee,gg=o2.eg(x);assert o2.calls==0 and o2.reused==1 and np.array_equal(g,gg);results['partial_and_resume']=dict(scf_E=before,full_E=e,cache_reused=o2.reused,gradient_recomputed=True);rep.close();target.write_text(json.dumps(results,indent=2));print('PASS partial and resume',flush=True)
