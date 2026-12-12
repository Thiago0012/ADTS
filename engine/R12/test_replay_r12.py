"""Independent replay against archived R11 protocol; failure injection and native resume."""
import bootstrap_r12
import numpy as np,json,tempfile,sys
from pathlib import Path
from resources_r7 import Resources
from gradient_r12 import gradient
from engine_r12 import scf
from run_r12 import main
from threadpoolctl import threadpool_limits
from numba import set_num_threads
from oracle_r12 import Oracle
from report_r12 import Report
set_num_threads(2);root=Path(__file__).resolve().parent;out={}
arch=json.loads((root.parent/'R11/quantum_tests.json').read_text());rng=np.random.default_rng(81)
with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=2):
    res=Resources(700,td,64)
    for key,els,x,ch,b in [('water',['O','H','H'],[[0,0,0],[1.43,0,1.1],[-1.43,0,1.1]],0,'sto-3g'),('OHminus',['O','H'],[[0,0,0],[0,0,1.85]],-1,'6-31+g(d,p)-6d')]:
        print('BEGIN',key,flush=True);x=np.array(x,float);kw=dict(grid=(18,8,16),res=res,dielectric=78.4,surface_n=50,chol_tol=1e-9,surface_gamma=.00008,radii={'O':1.56,'H':1.22},surface_scheme='lebedev');r,g=gradient(els,x,ch,1,b,'pbe0',**kw);v=rng.normal(size=x.shape);v/=np.linalg.norm(v);an=float(np.sum(g*v));delta=abs(r['E']-arch[key]['test_E']);dg=abs(an-arch[key]['analytic']);assert delta<1e-9 and dg<1e-8,(delta,dg);out[key]=dict(E=r['E'],old_E=arch[key]['test_E'],delta_E=delta,analytic=an,old_analytic=arch[key]['analytic'],directional_difference=dg,old_fd=arch[key]['fd'][-1],difference_to_old_fd=abs(an-arch[key]['fd'][-1]));print(out[key],flush=True);(root/'replay_tests.json').write_text(json.dumps(out,indent=2))
    work=Path(td)/'failure';work.mkdir();rep=Report(work,'failure',['H','H']);res=Resources(650,work/'scratch',64);orig=res.check
    def fail(n,label):
        if label=='Blocked Cholesky gradient work arrays':raise MemoryError('injected post-SCF test')
        orig(n,label)
    res.check=fail;kw=dict(res=res,name='sto-3g',charge=0,mult=1,method='hf',grid=(18,8,16));o=Oracle(['H','H'],kw,work,5,rep);x=np.array([[0.,0.,0.],[0.,0.,1.4]])
    try:o.eg(x);raise AssertionError('expected failure')
    except MemoryError:pass
    k=o.key(x);scf_record=work/'checkpoint'/(k+'.scf.json');assert scf_record.exists() and not (work/'checkpoint'/(k+'.json')).exists();assert 'FINAL SINGLE POINT ENERGY' in (work/'failure.out').read_text();assert (work/'failure.last_scf.xyz').exists();before=json.loads(scf_record.read_text())['E'];res.check=orig;e,g=o.eg(x);assert abs(e-before)<1e-12
    o2=Oracle(['H','H'],kw,work,5,rep);ee,gg=o2.eg(x);assert o2.calls==0 and o2.reused==1 and np.array_equal(g,gg);out['partial_and_resume']=dict(scf_E=before,full_E=e,cache_reused=o2.reused,gradient_recomputed=True);rep.close();(root/'replay_tests.json').write_text(json.dumps(out,indent=2));print('PASS partial and resume',flush=True)
