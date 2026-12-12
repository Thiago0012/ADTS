#!/usr/bin/env python3
"""ADTS v0.19 native job runner. No external quantum engine."""
import os,sys,json,hashlib,time,argparse,shutil,traceback,math
from pathlib import Path
ROOT=Path(__file__).resolve().parent;R6=ROOT.parent/'ADTS_Motor_Integrado_v0.18';R5=R6/'ADTS_Motor_Independente_v0.17';sys.path[:0]=[str(R6),str(R5)]
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('OMP_NUM_THREADS','1');os.environ.setdefault('NUMBA_NUM_THREADS','4')
import numpy as np
from input_r7 import parse,write_xyz,xyz_text,sha
from basis_r7 import basis,Z
from resources_r7 import Resources,available
from engine_r7 import scf as packed
from paths_r7 import vib,local,classify,connect,distance
from numba import set_num_threads,config
from threadpoolctl import threadpool_limits
K=627.509474

def dump(p,obj):
 p=Path(p);t=p.with_suffix(p.suffix+'.tmp');t.write_text(json.dumps(obj,indent=2,allow_nan=False,default=lambda v:v.tolist() if isinstance(v,np.ndarray) else v.item() if isinstance(v,np.generic) else str(v)));os.replace(t,p)
def digest(obj):return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def protocol(d):
 return {k:d[k] for k in ('method','basis','backend','charge','mult','elements','grid','ax','omega','unrestricted','dielectric','surface_n','solver','dispersion_s6','chol_tol','fd_step','maxiter','radii','masses')}
def preflight(d,res):
 if d['method']=='cndo-g':return dict(atoms=len(d['elements']),valence_backend='historical CNDO-G; existing 600-orbital guard remains')
 b=basis(tuple(d['elements']),d['basis']);n=len(b[0]);a=res.report(n,len(d['elements']),d['surface_n']);i,j=np.tril_indices(n);m=int(np.sum(b[-1][i]*b[-1][j]));p=len(i);a.update(electrons=sum(Z[e] for e in d['elements'])-d['charge'],primitive_pairs=m,packed_pair_buffer_bytes=m*(40+32*int(np.max(np.prod(b[1][i]+b[1][j]+1,axis=1)))),old_padded_pair_buffer_bytes=p*int(b[-1].max())**2*424,packed_factor_worst_bytes=8*p*p,legacy_dense_bytes=8*n**4,grid_points=len(d['elements'])*math.prod(d['grid']))
 return a
class Evaluator:
 def __init__(self,d,root,res,log,identity):
  self.d=d;self.root=root;self.res=res;self.log=log;self.identity=identity;self.calls=0;self.reused=0;self.cache={};self.cdir=root/'checkpoint';self.cdir.mkdir(exist_ok=True)
 def key(self,x,kind):return hashlib.sha256(self.identity.encode()+kind.encode()+np.ascontiguousarray(x,dtype='<f8').tobytes()).hexdigest()
 def cached(self,x,kind):
  k=self.key(x,kind);p=self.cdir/(k+'.json')
  if k in self.cache:return self.cache[k]
  if p.exists():
   v=json.loads(p.read_text());expected=v.pop('checksum',None)
   if expected!=digest(v) or v['key']!=k or v['protocol']!=self.identity or not np.array_equal(v['x'],x):raise ValueError('Checkpoint integrity mismatch')
   self.reused+=1;self.cache[k]=v;return v
  return None
 def save(self,x,kind,o,g=None):
  if not np.isfinite(o['E']) or (g is not None and (np.shape(g)!=np.shape(x) or not np.isfinite(g).all())):raise RuntimeError('Nonfinite energy/gradient')
  k=self.key(x,kind);v=dict(key=k,protocol=self.identity,x=np.asarray(x).tolist(),electronic=o,gradient=None if g is None else np.asarray(g).tolist());v=json.loads(json.dumps(v,default=lambda z:z.tolist() if isinstance(z,np.ndarray) else z.item() if isinstance(z,np.generic) else str(z),allow_nan=False));dump(self.cdir/(k+'.json'),dict(v,checksum=digest(v)));self.cache[k]=v;
  with (self.root/'evaluations.trj.xyz').open('a') as f:f.write(xyz_text(self.d['elements'],x,f'{kind} E={o["E"]:.12f} Eh; evaluation, not accepted optimizer trajectory'))
  self.log(f'EVAL {self.calls:6d} {kind:8s} E={o["E"]:.12f} Eh'+('  |g|=%.6e'%np.linalg.norm(g) if g is not None else ''));return v
 def charge(self):
  if self.calls>=self.d['budget']:raise RuntimeError('New evaluation budget exhausted; resume retains completed evaluations')
  self.calls+=1;self.log(f'BEGIN EVALUATION {self.calls}')
 def kwargs(self):
  d=self.d;return dict(charge=d['charge'],mult=d['mult'],name=d['basis'],method=d['method'],maxiter=d['maxiter'],grid=tuple(d['grid']),ax=d['ax'],omega=d['omega'],unrestricted=d['unrestricted'],dielectric=d['dielectric'],surface_n=d['surface_n'],chol_tol=d['chol_tol'])
 def correction(self,x,o,g=None):
  if self.d['dispersion_s6'] is not None:
   from dispersion_r5 import d2
   e,dg=d2(self.d['elements'],x,self.d['dispersion_s6']);o=dict(o,E=o['E']+e,dispersion=e);g=None if g is None else g+dg
  return o,g
 def energy(self,x):
  x=np.asarray(x,float).reshape(-1,3);v=self.cached(x,'energy') or self.cached(x,'gradient')
  if v is not None:return v['electronic']['E'],v['electronic']
  d=self.d;e=d['elements'];self.charge()
  if d['backend']=='packed':o=packed(e,x,res=self.res,solver=d['solver'],radii=d['radii'],**self.kwargs())
  elif d['backend']=='legacy':
   from engine_r5 import scf
   n=len(basis(tuple(e),d['basis'])[0]);self.res.check(8*n**4*3+8*len(e)*math.prod(d['grid'])*n*10,'Legacy dense energy')
   o=scf(e,x,screen=0.,**self.kwargs())
  else:
   from semi_gradient_r6 import gradient
   o,_=gradient(e,x,d['charge'],d['mult'])
  o,_=self.correction(x,o);self.save(x,'energy',o);return o['E'],o
 def eg(self,x):
  x=np.asarray(x,float).reshape(-1,3);v=self.cached(x,'gradient')
  if v is not None:return v['electronic']['E'],np.array(v['gradient'])
  d=self.d;e=d['elements'];m=d['method'];b=d['basis'];q=d['charge'];mult=d['mult'];g=None
  if d['backend']=='semi':
   from semi_gradient_r6 import gradient
   self.charge();o,g=gradient(e,x,q,mult);o=dict(o,gradient_kind='analytic CNDO-G experimental')
  elif d['backend']=='legacy' and m=='hf' and d['dielectric'] is None and b in ('sto-3g','6-31g') and d['maxiter']==160:
   from hf_gradient import gradient
   self.res.check(8*len(basis(tuple(e),b)[0])**4*3,'Legacy HF gradient');self.charge();o,g=gradient(e,x,q,mult,b);o=dict(o,gradient_kind='analytic legacy HF');o,g=self.correction(x,o,g)
  elif d['backend']=='legacy' and m in ('pbe','pbe0','lc-lda-pbec') and d['maxiter']==160:
   from derivatives_r5 import gradient
   n=len(basis(tuple(e),b)[0]);self.res.check(8*n**4*4+8*len(e)*math.prod(d['grid'])*n*15,'Legacy analytic KS gradient');self.charge();o,g=gradient(e,x,q,b,m,tuple(d['grid']),d['ax'],d['dielectric'],d['surface_n'],d['dispersion_s6'],mult=mult,unrestricted=d['unrestricted'],omega=d['omega'])
  else:
   E,o=self.energy(x);h=d['fd_step'];z=x.ravel();g=np.array([(self.energy(z+h*v)[0]-self.energy(z-h*v)[0])/(2*h) for v in np.eye(len(z))]).reshape(x.shape);o=dict(o,gradient_kind=f'central energy FD, h={h} bohr')
  self.save(x,'gradient',o,g);return o['E'],np.asarray(g)
 def hessian(self,x,V=None,h=None):
  x=np.asarray(x).reshape(-1,3);V=np.eye(x.size) if V is None else V;h=self.d['hess_step'] if h is None else h
  if not V.shape[1]:return np.empty((0,0))
  H=np.column_stack([V.T@(self.eg(x+h*v.reshape(x.shape))[1]-self.eg(x-h*v.reshape(x.shape))[1]).ravel()/(2*h) for v in V.T]);asym=float(np.max(abs(H-H.T)));self.log(f'HESSIAN h={h} asymmetry={asym:.3e}')
  if asym>max(1e-4,self.d['ctol']*10):raise RuntimeError('Hessian numerical asymmetry too large')
  return (H+H.T)/2

def execute(inp,out,resume):
 inp=Path(inp).resolve();out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
 if any(out.iterdir()) and not resume:raise ValueError('Output directory not empty; use --resume only for identical job')
 # Atomic exclusive lock prevents concurrent writes. Interrupted jobs require explicit removal of stale lock.
 lock=out/'RUN.lock';fd=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY);os.write(fd,str(os.getpid()).encode());os.close(fd)
 name=inp.stem;logpath=out/(name+'.out');result=dict(version='0.19',status='inconclusive');ev=None;t=time.monotonic();accepted=not resume
 def log(s):
  with logpath.open('a') as f:f.write(str(s)+'\n')
  print(s,flush=True)
 try:
  d=parse(inp);d['geometry']=[list(a) for a in d['geometry']];p=protocol(d);code={str(f.relative_to(ROOT.parent)):sha(f) for base in (ROOT,R5,R6) for f in sorted(base.glob('*.py'))};identity=digest(dict(protocol=p,code=code));job=digest(dict(input=d,code=code));meta=out/'job.json'
  if resume:
   if not meta.exists() or json.loads(meta.read_text())['job_id']!=job:raise ValueError('Restart denied: input, source geometry, configuration or code changed')
   accepted=True
  else:
   (out/'source').mkdir();source=[]
   for i,(f,h) in enumerate(d['files'].items()):
    dest=out/'source'/f'{i:02d}_{Path(f).name}';shutil.copyfile(f,dest)
    if sha(dest)!=h:raise RuntimeError('Source changed during copy')
    source.append(dict(file=f,copy=str(dest.relative_to(out)),sha256=h))
   dump(meta,dict(job_id=job,protocol_id=identity,settings=d,source=source,code_sha256=code))
  res=Resources(d['memory_mib'],out/'scratch',d['block']);requested=res.limit
  if d['task']!='plan':res.limit=min(res.limit,int(available()*.80))
  nthreads=d['threads']
  if nthreads>config.NUMBA_NUM_THREADS:raise ValueError(f'Launch with NUMBA_NUM_THREADS={nthreads} or higher')
  set_num_threads(nthreads);e=d['elements'];x=np.array(d['geometry']);a=preflight(d,res);a['requested_memory_bytes']=requested;result.update(protocol=p,protocol_id=identity,job_id=job,preflight=a,elements=e,x=x.tolist(),task=d['task'],units=dict(x='bohr',E='Eh',gradient='Eh/bohr',hessian='Eh/bohr²'),warnings=['Prototype; nuclear stationarity does not establish electronic stability or experimental accuracy','Cavity is electrostatic continuum, not SMD','Branch relaxation is not IRC'])
  log(f'ADTS 0.19 | {name} | {d["task"]} | {d["method"]}/{d["basis"]} | {d["backend"]}');log(json.dumps(a));write_xyz(out/(name+'.input.xyz'),e,x,'ADTS input; angstrom')
  ev=Evaluator(d,out,res,log,identity);task=d['task'];dump(out/(name+'.json'),result)
  with threadpool_limits(limits=nthreads):
   if task=='plan':result['status']='planned_only'
   elif task=='sp':E,o=ev.energy(x);result.update(E=E,electronic=o,status='energy_converged')
   else:
    if task in ('opt','optts','optts-connect'):x,info=local(ev,x,d,'opt' if task=='opt' else 'optts');result.update(x=x.tolist(),optimizer=info)
    E,g=ev.eg(x);result.update(E=E,gradient=g.tolist(),gradient_norm=float(np.linalg.norm(g)),status='gradient_computed');np.savetxt(out/(name+'.grad'),g,header='ADTS native gradient v1 | Eh/bohr | one atom per row')
    if task in ('freq','opt','optts','optts-connect','connect'):
     c,mode=classify(ev,x,d);result['classification']=c;result['status']='nuclear_'+c['kind'];result['electronic_stability']='not_checked';H=ev.hessian(x);np.savetxt(out/(name+'.hess'),H,header='ADTS native Cartesian Hessian v1 | Eh/bohr^2; NOT ORCA hess format');result['hessian']=H.tolist()
     from adts_el import MASS
     if d['masses'] is not None or all(a in MASS for a in e):
      from scipy.linalg import null_space
      masses=np.array(d['masses'] if d['masses'] is not None else [MASS[a] for a in e]);rr=x-np.average(x,axis=0,weights=masses);ss=np.repeat(np.sqrt(masses),3);rig=np.column_stack([np.tile(v,len(x)) for v in np.eye(3)]+[np.cross(v,rr).ravel() for v in np.eye(3)]);Q=null_space((ss[:,None]*rig).T)/ss[:,None];result['masses_amu']=masses.tolist();w=np.linalg.eigvalsh(Q.T@H@Q);f=np.sign(w)*np.sqrt(abs(w))*5140.487;result['frequencies_cm1']=f.tolist();np.savetxt(out/(name+'.freq'),f,header='Harmonic wavenumbers cm^-1; negative denotes imaginary')
     else:result['warnings'].append('Isotope masses unavailable; frequencies not calculated')
     dump(out/(name+'.json'),result)
     if task in ('connect','optts-connect'):
      if c['kind']!='index1':raise RuntimeError('Candidate is not an index-one stationary point')
      branches=connect(ev,x,d,c,mode);result['branches']=branches;ok=all(b['status']=='minimum_recovered' for b in branches);result['status']='two_nuclear_minima_recovered' if ok else 'connectivity_inconclusive'
      for j,b in enumerate(branches):
       if 'x'in b:write_xyz(out/f'{name}.branch{j}.xyz',e,np.array(b['x']),b['status']);(out/f'{name}.branch{j}.trj.xyz').write_text(''.join(xyz_text(e,np.array(v['x']),f'E={v["E"]:.12f} Eh') for v in b['path']))
      if ok and set(d['endpoints'])=={'reactant','product'}:
       match=lambda b,k:b['matches'][k]['rmsd_A']<=.03 and b['matches'][k]['max_atom_A']<=.08
       result['matches_requested_endpoints']=bool((match(branches[0],'reactant') and match(branches[1],'product')) or (match(branches[1],'reactant') and match(branches[0],'product')))
  if 'E'in result:write_xyz(out/(name+'.xyz'),e,x,f'ADTS E={result["E"]:.12f} Eh; {result["status"]}')
 except Exception as ex:
  if not accepted:print(str(ex),file=sys.stderr);return 2
  result.update(status='inconclusive',error=str(ex));log('ERROR '+str(ex));(out/'error.traceback.txt').write_text(traceback.format_exc())
 finally:
  if accepted:
   result.update(new_evaluations=ev.calls if ev else 0,reused_checkpoints=ev.reused if ev else 0,seconds=time.monotonic()-t);dump(out/(name+'.json'),result);log('FINAL STATUS '+result['status'])
  lock.unlink(missing_ok=True)
 return 0 if result['status'] not in ('inconclusive','nuclear_unconfirmed','connectivity_inconclusive') else 2
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('input');p.add_argument('--out',required=True);p.add_argument('--resume',action='store_true');a=p.parse_args();sys.exit(execute(a.input,a.out,a.resume))
