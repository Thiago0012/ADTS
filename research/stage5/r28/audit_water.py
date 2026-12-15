import sys,json,time,tempfile,math
from pathlib import Path
import numpy as np
P=Path(sys.argv[1]);W=Path(__file__).parent;sys.path.insert(0,str(P/'R12'))
from contract_r28 import parse,validate_electronic,validate_gradient
from energy_r28 import scf,gradient,specification
from basis_r7 import Z,basis
from resources_r12 import JobResources
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from scipy.spatial.transform import Rotation
# Reuse central *stored* gradients; independent fresh SP energies and rotated E/g.
results=[]
for case in ['water_gc2','water_LC']:
 p=W/(case+'.inp');sm=W/(case+'.adts')/(case+'.summary.json')
 for i in range(180):
  if sm.exists():break
  time.sleep(.5)
 if not sm.exists():continue
 s=json.loads(sm.read_text());d=parse(p);x=np.array(d['geometry']);g=np.array(s['gradient']);e=s['E'];rng=np.random.default_rng(28);v=rng.normal(size=x.shape);v-=v.mean(0);v/=np.linalg.norm(v);h=1e-3
 kw={k:d[k] for k in ('charge','mult','method','ax','omega','unrestricted','dielectric','surface_n','surface_scheme','surface_width','surface_gamma','nonpolar','radii','chol_tol','solver','maxiter','scf_mode','grid_cache','stability_check','adjoint_mode','derivative_budget','fixed_pivots','dispersion','dispersion_s6','dispersion_atm')};kw.update(name=d['basis'],grid=tuple(d['grid']));spec=specification(d['method'],d['ax'],d['dispersion'],d['dispersion_s6'],d['dispersion_atm'],d['omega']);ne=sum(Z[z] for z in d['elements'])-d['charge'];set_num_threads(2)
 t=time.monotonic()
 try:
  with tempfile.TemporaryDirectory() as tmp,threadpool_limits(limits=2):
   res=JobResources(1000,tmp,128);kw['res']=res
   E=[]
   for step in (h,-h,h/2,-h/2):
    a=scf(d['elements'],x+step*v,**kw);E.append(validate_electronic(a,ne,spec))
   fd=(E[0]-E[1])/(2*h);fd2=(E[2]-E[3])/h
   Q=Rotation.from_rotvec([.43,-.72,.31]).as_matrix();a,gr=gradient(d['elements'],x@Q,**kw);er,gr=validate_gradient(a,gr,x.shape,ne,spec)
   err=abs(fd2-float(np.sum(g*v)));rot=float(np.max(abs(gr-g@Q)))
   out=dict(case=case,fd_h=fd,fd_half=fd2,analytic=float(np.sum(g*v)),directional_error=err,rotation_gradient_error=rot,rotation_energy_error=abs(er-e),directional_pass=err<1e-6,angular_pass=rot<1e-5,seconds=time.monotonic()-t,additional_evaluations=5)
 except Exception as exc:out=dict(case=case,error=repr(exc),seconds=time.monotonic()-t)
 results.append(out);(W/'derivative_audit.json').write_text(json.dumps(results,indent=2));print(json.dumps(out),flush=True)
