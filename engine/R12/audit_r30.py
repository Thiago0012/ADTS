"""Bounded native E/g qualification; no changes to the PES."""
import bootstrap_r12
import argparse,json,os,tempfile,time,signal
from pathlib import Path
import numpy as np
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from contract_r30 import parse,validate_electronic,validate_gradient
from energy_r28 import scf,gradient,specification
from basis_r7 import Z
from resources_r12 import JobResources
KEYS=('charge','mult','method','ax','omega','unrestricted','dielectric','surface_n','surface_scheme','surface_width','surface_gamma','nonpolar','radii','chol_tol','solver','maxiter','scf_mode','grid_cache','stability_check','adjoint_mode','derivative_budget','fixed_pivots','dispersion','dispersion_s6','dispersion_atm')
def rotation(seed):
 q,_=np.linalg.qr(np.random.default_rng(seed).normal(size=(3,3)));q[:,0]*=np.linalg.det(q);return q
def write(path,result):
 from qualify_r30 import save
 save(path,json.loads(json.dumps(result,allow_nan=False,default=lambda z:z.item())))
def run(d,path,mode,*,scf_fn=scf,gradient_fn=gradient,schema="adts-r30-audit-v1"):
 x=np.array(d['geometry'],float);els=d['elements'];
 if mode=='fd' and len(x)<2:raise ValueError('Directional nuclear audit requires at least two atoms')
 ne=sum(Z[e] for e in els)-d['charge'];spec=specification(d['method'],d['ax'],d['dispersion'],d['dispersion_s6'],d['dispersion_atm'],d['omega'])
 result=dict(schema=schema,status='incomplete',mode=mode,model=spec,basis=d['basis'],charge=d['charge'],multiplicity=d['mult'],grid=d['grid'],surface_n=d['surface_n'] if d['dielectric'] is not None else None,geometry_bohr=x.tolist(),thresholds=dict(fd=1e-6,rotation_gradient=1e-5,rotation_energy=2e-6),evaluations=[],tests=[]);
 if path.exists() or path.is_symlink():raise FileExistsError('Choose fresh audit output')
 with path.open('x') as f:json.dump(result,f,indent=2)
 needed=(5 if d['fixed_pivots'] is not None else 6) if mode=='fd' else 3
 if d['budget']<needed or d['derivative_budget']!=0:
  result.update(error='Insufficient evaluation budget or screened derivatives not allowed',required_evaluations=needed);write(path,result);return 2
 set_num_threads(d['threads'])
 with tempfile.TemporaryDirectory(prefix='adts_audit_',dir=os.environ.get('ADTS_SCRATCH',str(path.parent))) as t,threadpool_limits(limits=d['threads']):
  kw={k:d[k] for k in KEYS};kw.update(name=d['basis'],grid=tuple(d['grid']),res=JobResources(d['memory_mib'],Path(t),d['block']))
  seed=[None]
  def evaluate(label,y,eg=True,override=None):
   args=dict(kw);args.update(override or {});start=time.perf_counter()
   def remember(x,C,occ):
    if mode=='fd' and label in ('anchor','center'):seed[0]=(x.copy(),tuple(c[:,:n].copy() for c,n in zip(C,occ)))
   if mode=='fd':args.update(orbital_seed=seed[0],on_orbitals=remember)
   def event(stage,**data):
    if stage in ('SCF_BEGIN','SCF_ITERATION','SCF_GUESS','SCF_COLD_FALLBACK','SCF_CONVERGED'):print(label,stage,data,flush=True)
   kw['res'].reporter=event
   if eg:r,g=gradient_fn(els,y,**args);validate_gradient(r,g,y.shape,ne,spec)
   else:r=scf_fn(els,y,**args);validate_electronic(r,ne,spec);g=None
   rec=dict(label=label,E=r['E'],gradient=None if g is None else g.tolist(),seconds=time.perf_counter()-start,rank=r['eri_meta']['rank'],residual=r['residual'],S2=r['S2'],pivots=r['eri_meta']['pivots'],scf_control=r.get('scf_control'),components=r.get('gradient_components'),geometry_bohr=y.tolist());result['evaluations'].append(rec);write(path,result);print(label,rec['seconds'],flush=True);return r,g
  try:
   if mode=='fd':
    if d['method']=='lc-lda-pbec':raise ValueError('LC common-pivot directional audit not supported')
    if d['fixed_pivots'] is not None:anchor=list(d['fixed_pivots'])
    else:
     r,_=evaluate('anchor',x,False,{'chol_tol':min(d['chol_tol']*.01,1e-12)});anchor=r['eri_meta']['pivots']
    opts={'fixed_pivots':anchor};r,g=evaluate('center',x,True,opts)
    if len(x)==2:v=np.array([x[0]-x[1],x[1]-x[0]])
    else:v=np.random.default_rng(29).normal(size=x.shape);v-=v.mean(0)
    v/=np.linalg.norm(v);analytic=float(np.sum(g*v));result['direction']=v.tolist()
    for h in (.001,.0005):
     a,_=evaluate(f'minus_{h}',x-h*v,False,opts);b,_=evaluate(f'plus_{h}',x+h*v,False,opts);fd=(b['E']-a['E'])/(2*h);err=abs(fd-analytic);result['tests'].append(dict(kind='directional_fd',h=h,analytic=analytic,numeric=fd,error=err,passed=err<=1e-6));write(path,result)
   else:
    r,g=evaluate('center',x)
    for seed in (20,27):
     q=rotation(seed);b,h=evaluate(f'rotation_{seed}',x@q);de=abs(b['E']-r['E']);dg=float(np.max(np.linalg.norm(h-g@q,axis=1)));parts={k:float(np.max(np.linalg.norm(np.array(b['gradient_components'][k])-np.array(v)@q,axis=1))) for k,v in r['gradient_components'].items()};result['tests'].append(dict(kind='rotation',seed=seed,matrix=q.tolist(),energy_error=de,gradient_atom_norm_error=dg,component_errors=parts,passed=dg<=1e-5 and de<=2e-6));write(path,result)
   result['status']='sampled_pass' if all(t['passed'] for t in result['tests']) else 'sampled_fail'
  except (Exception,KeyboardInterrupt) as e:
   result.update(status='incomplete',error=repr(e));write(path,result);raise
  finally:write(path,result)
 return 0 if result['status']=='sampled_pass' else 2
def main(run_fn=run):
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('input');p.add_argument('--output',required=True);p.add_argument('--mode',choices=('fd','rotation'),required=True);a=p.parse_args();out=Path(a.output)
 if out.exists():raise FileExistsError('Choose fresh audit output')
 return run_fn(parse(a.input),out,a.mode)
if __name__=='__main__':
 signal.signal(signal.SIGTERM,lambda *args: (_ for _ in ()).throw(KeyboardInterrupt('SIGTERM')))
 try:raise SystemExit(main())
 except (ValueError,RuntimeError,OSError,MemoryError,KeyboardInterrupt) as e:print('ADTS AUDIT NOT COMPLETED:',e);raise SystemExit(2)
