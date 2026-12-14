"""Preflight: select a fixed quadrature from real native E/g evaluations.
No automatic protocol change during trajectory; reference quadrature is a numerical reference, not a chemical benchmark.
"""
import argparse,json,time,tempfile,os
from pathlib import Path
import bootstrap_r12
import numpy as np
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from input_r27 import parse
from energy_r27 import gradient
from resources_r12 import JobResources
from grid_r18 import count

PROFILES=((50,29,1),(75,41,1),(100,65,1))
def select(els,x,kw,profiles=PROFILES,rotations=2,displacements=1,gtol=1e-5,etol=2e-6,compare_tol=5e-6):
    if kw['method']=='hf':raise ValueError('Grid preflight applies to DFT, not HF')
    if not 1<=rotations<=4 or not 0<=displacements<=2:raise ValueError('Bounded audit: 1-4 rotations, 0-2 displacements')
    rng=np.random.default_rng(27);qs=[np.eye(3)];xs=[np.array(x,float)]
    for _ in range(rotations):
        q,_=np.linalg.qr(rng.normal(size=(3,3)));q[:,0]*=np.linalg.det(q);qs.append(q)
    for _ in range(displacements):
        v=rng.normal(size=x.shape);v-=v.mean(0);v/=np.linalg.norm(v);xs.append(x+.05*v)
    rows=[];ref=None
    # Dense reference first, so lower profiles have warmed kernels. No timing comparison to reference claimed on cold run.
    for p in reversed(profiles):
        gmax=0.;emax=0.;de=0.;dg=0.;values=[];t=time.perf_counter();calls=0
        for k,y in enumerate(xs):
            r,g=gradient(els,y,**dict(kw,grid=p));calls+=1;values.append((r['E'],g))
            for q in qs[1:]:
                b,h=gradient(els,y@q,**dict(kw,grid=p));calls+=1;gmax=max(gmax,float(np.max(abs(h-g@q))));emax=max(emax,abs(b['E']-r['E']))
            if ref is not None:
                de=max(de,abs(r['E']-ref[k][0]));dg=max(dg,float(np.max(abs(g-ref[k][1]))))
        if ref is None:ref=values
        ok=gmax<=gtol and emax<=etol and de<=etol and dg<=compare_tol
        rows.append(dict(grid=p,points_per_atom=count(p),max_rotation_gradient_error=gmax,max_rotation_energy_error=emax,max_reference_energy_difference=de,max_reference_gradient_difference=dg,seconds=time.perf_counter()-t,evaluations=calls,passed=bool(ok)))
    ref_pass=rows[0]['passed'];passed=[r for r in rows if r['passed']] if ref_pass else []
    best=min(passed,key=lambda r:r['points_per_atom']) if passed else None
    return dict(status='sampled_protocol_passed' if best else 'inconclusive',selected_grid=best['grid'] if best else None,profiles=rows,reference_grid=profiles[-1],rotations=[q.tolist() for q in qs],geometries_bohr=[y.tolist() for y in xs],thresholds=dict(rotation_gradient=gtol,energy=etol,reference_gradient=compare_tol),scope='sampled fixed-grid preflight; solvent and electronic root continuity not certified; no grid change in subsequent search')

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('input');p.add_argument('--output',required=True);p.add_argument('--rotations',type=int,default=2);p.add_argument('--displacements',type=int,default=1);a=p.parse_args();d=parse(a.input);out=Path(a.output);x=np.asarray(d['geometry']);els=d['elements'];set_num_threads(d['threads'])
 if out.exists():raise FileExistsError('Choose a fresh report path')
 with tempfile.TemporaryDirectory() as t,threadpool_limits(limits=d['threads']):
  res=JobResources(d['memory_mib'],Path(t),d['block']);kw={k:d[k] for k in ('charge','mult','method','ax','omega','unrestricted','dielectric','surface_n','surface_scheme','surface_width','surface_gamma','nonpolar','radii','chol_tol','solver','maxiter','scf_mode','grid_cache','stability_check','adjoint_mode','derivative_budget','fixed_pivots','dispersion','dispersion_s6','dispersion_atm')};kw.update(name=d['basis'],res=res);r=select(els,x,kw,rotations=a.rotations,displacements=a.displacements);out.write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2));return 0 if r['selected_grid'] else 2
if __name__=='__main__':raise SystemExit(main())
