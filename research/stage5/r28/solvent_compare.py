import sys,time,json,tempfile
from pathlib import Path
import numpy as np
P=Path(sys.argv[1]);W=Path(__file__).parent;sys.path.insert(0,str(P/'R12'))
import bootstrap_r12
from cavity_r16 import Cavity as Old
from solvent_r28 import Cavity as New
from resources_r12 import JobResources
from threadpoolctl import threadpool_limits
from numba import set_num_threads
from energy_r27 import gradient as old_g
from energy_r28 import gradient as new_g,specification
from contract_r28 import validate_gradient
from basis_r7 import Z
set_num_threads(2)
with tempfile.TemporaryDirectory() as t,threadpool_limits(limits=2):
 r=JobResources(1000,t,128);x=np.array([[0.,0.,0.],[1.81,0.,0.],[-.45,1.75,0.]]);rad=np.array([1.52,1.2,1.2])/.529177210903
 a=Old(x,rad,590,r,'dense',scheme='lebedev-gc2');b=New(x,rad,590,r,'dense',scheme='lebedev-gc2');rng=np.random.default_rng(28);rhs=[rng.normal(size=len(a.p)) for _ in range(8)];vals=[];times=[]
 for c in (a,b):
  t0=time.perf_counter();v=[c.solve(v) for v in rhs];times.append(time.perf_counter()-t0);vals.append(v)
 err=max(float(np.max(abs(u[0]-v[0]))) for u,v in zip(*vals));direct=max(float(np.linalg.norm(a.matvec(v[0])-f)) for v,f in zip(vals[1],rhs));out=dict(cavity=dict(points=len(a.p),rhs_count=len(rhs),charge_error=err,direct_residual=direct,old_seconds=times[0],new_seconds=times[1],matrix_bytes=b.matrix.nbytes if b.matrix is not None else 0,passed=err<1e-10 and direct<1e-8));print(json.dumps(out),flush=True);(W/'solvent_comparison.json').write_text(json.dumps(out,indent=2));del a,b,vals
 kw=dict(charge=0,mult=1,name='sto-3g',method='pbe0',grid=(75,41,1),dielectric=78.4,surface_n=590,surface_scheme='lebedev-gc2',solver='dense',res=r)
 values=[];tim=[]
 # first call warms JIT, then alternate paired timings. No cold/warm comparison.
 old_g(['O','H','H'],x,**kw)
 for f in (old_g,new_g,old_g,new_g):
  t0=time.perf_counter();o,g=f(['O','H','H'],x,**kw);validate_gradient(o,g,x.shape,10,specification('pbe0'));tim.append(time.perf_counter()-t0);values.append((o,g));print('E/g',tim[-1],o['E'],flush=True)
 E=max(abs(v[0]['E']-values[0][0]['E']) for v in values);G=max(float(np.max(abs(v[1]-values[0][1]))) for v in values)
 out['molecule']=dict(case='H2O PBE0/STO-3G GC2-590 Lebedev75/590',E=values[0][0]['E'],energy_error=E,gradient_error=G,old_seconds=tim[::2],new_seconds=tim[1::2],old_median=float(np.median(tim[::2])),new_median=float(np.median(tim[1::2])),solvent_meta=values[1][0]['solvent_meta'],passed=E<1e-9 and G<1e-8);(W/'solvent_comparison.json').write_text(json.dumps(out,indent=2));print(json.dumps(out),flush=True)
