"""Stricter fixed-grid preflight. Candidate grids must pass against a finer reference.
The finest reference is never returned as a self-validated candidate. No PES changes.
"""
import bootstrap_r12
import time
import numpy as np
import qualify_r27 as cli
from qualify_r28 import checked,parse
from grid_r18 import count
from audit_r29 import rotation
PROFILES=((50,29,1),(75,41,1),(100,65,1),(120,77,1))
def atom_error(a,b):return float(np.max(np.linalg.norm(np.asarray(a)-np.asarray(b),axis=1)))
def select(els,x,kw,profiles=PROFILES,rotations=2,displacements=1,gtol=1e-5,etol=2e-6,compare_tol=5e-6,evaluator=checked):
 if kw['method']=='hf':raise ValueError('Grid preflight applies to DFT, not HF')
 if not 2<=rotations<=4 or not 0<=displacements<=2:raise ValueError('Use 2-4 rotations, 0-2 displacements')
 if len(profiles)<2 or any(count(a)>=count(b) for a,b in zip(profiles,profiles[1:])):raise ValueError('Strictly increasing profiles with independent finer reference required')
 qs=[np.eye(3)]+[rotation(s) for s in (20,27,29,41)[:rotations]];xs=[np.asarray(x,float)];rng=np.random.default_rng(29)
 for _ in range(displacements):
  if len(x)<2:raise ValueError('Atomic systems have no internal displacement; use --displacements 0')
  v=rng.normal(size=x.shape);v-=v.mean(0);v/=np.linalg.norm(v);xs.append(x+.05*v)
 rows=[];ref=None
 for p in reversed(profiles):
  values={};gm=em=dg=de=0.;t=time.perf_counter();samples=[]
  for i,y in enumerate(xs):
   for j,q in enumerate(qs):
    r,g=evaluator(els,y@q,**dict(kw,grid=p));g=np.asarray(g,float);E=float(r['E']);values[i,j]=(E,g)
    if j:
     a,b=values[i,0];gm=max(gm,atom_error(g,b@q));em=max(em,abs(E-a))
    if ref is not None:
     a,b=ref[i,j];dg=max(dg,atom_error(g,b));de=max(de,abs(E-a))
    samples.append(dict(geometry=i,orientation=j,E=E))
  is_ref=ref is None;angular=gm<=gtol and em<=etol
  if is_ref:ref=values;ref_ok=angular
  ok=not is_ref and angular and ref_ok and de<=etol and dg<=compare_tol
  rows.append(dict(grid=p,points_per_atom=count(p),is_reference=is_ref,reference_angular_pass=ref_ok,max_rotation_gradient_error=gm,max_rotation_energy_error=em,max_reference_energy_difference=None if is_ref else de,max_reference_gradient_difference=None if is_ref else dg,seconds=time.perf_counter()-t,evaluations=len(values),passed=bool(ok),samples=samples))
 passed=[r for r in rows if r['passed']];best=min(passed,key=lambda r:r['points_per_atom']) if passed else None
 return dict(status='sampled_protocol_passed' if best else 'inconclusive',selected_grid=best['grid'] if best else None,profiles=rows,reference_grid=profiles[-1],rotations=[q.tolist() for q in qs],geometries_bohr=[y.tolist() for y in xs],thresholds=dict(rotation_gradient_atom_norm=gtol,energy=etol,reference_gradient_atom_norm=compare_tol),scope='sampled fixed-grid preflight; all orientations compared to a finer reference; same cavity, no certification of solvent, roots or global continuity')
if __name__=='__main__':
 cli.parse=parse;cli.select=select
 try:raise SystemExit(cli.main())
 except (ValueError,RuntimeError,OSError,MemoryError,IndexError,TypeError) as e:print('ADTS QUALIFICATION NOT COMPLETED: '+str(e));raise SystemExit(2)
