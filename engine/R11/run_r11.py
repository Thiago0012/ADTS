"""ADTS R11 native input; nuclear-only stationary point evidence, not electronic/chemical certification."""
import bootstrap_r11
from pathlib import Path
import argparse,json,os,sys,shutil,hashlib,time,traceback
import numpy as np
from input_r11 import parse,read_xyz,write_xyz
from search_r9 import dump,ident,chart,distance,same
from oracle_r11 import OracleEG
from engine_r11 import scf
from resources_r7 import Resources,available
from vibrations_r10 import classify
from molecular_r11 import network
from optimize_r11 import minimize_molecule
from pes_r10 import hessian,refine
from branch_r10 import descend
from adts_el import MASS
from threadpoolctl import threadpool_limits
from numba import set_num_threads

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('input');p.add_argument('--out',required=True);p.add_argument('--structures',nargs='+',default=[]);p.add_argument('--memory',nargs='*',default=[]);p.add_argument('--fixed-atom-order',action='store_true');p.add_argument('--mesh',type=int,default=13);p.add_argument('--candidates',type=int,default=12);p.add_argument('--max-pairs',type=int);p.add_argument('--resume',action='store_true');p.add_argument('--unrelaxed',action='store_true');a=p.parse_args();d=parse(a.input);root=Path(a.out);root.mkdir(exist_ok=True,parents=True);lock=root/'RUN.lock';fd=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY);os.close(fd);label=Path(a.input).stem;out=dict(version='0.23',task=d['task'],status='incomplete',warning='Nuclear evidence on specified approximate PES only; solvent mesh, electronic stability and chemistry must be audited independently.');t=time.monotonic()
 try:
  if not a.resume and any(f.name!='RUN.lock' for f in root.iterdir()):raise ValueError('Use empty output directory or --resume')
  if d['backend']!='packed' or d['method'] not in ('hf','pbe','pbe0') or d['dispersion_s6'] is not None:raise ValueError('R11 packed HF/PBE/PBE0 only; use preserved older drivers for other methods')
  if a.mesh<3 or a.candidates<1 or (a.max_pairs is not None and a.max_pairs<1):raise ValueError('Invalid search options')
  if a.structures and (len(a.structures)<2 or not a.fixed_atom_order or d['task']!='sp'):raise ValueError('Network: use SP protocol, >=2 structures and --fixed-atom-order')
  if a.memory and not a.structures:raise ValueError('Memory geometries require network search')
  x=np.asarray(d['geometry']);els=d['elements'];m=np.array(d['masses'] if d['masses'] is not None else [MASS[e] for e in els]);res=Resources(d['memory_mib'],root/'scratch',d['block']);res.limit=min(res.limit,int(.8*available()));kw={k:d[k] for k in ('charge','mult','method','ax','omega','unrestricted','dielectric','surface_n','surface_scheme','surface_width','surface_gamma','radii','chol_tol','solver','maxiter')};kw.update(name=d['basis'],grid=tuple(d['grid']),res=res);o=OracleEG(els,kw,root,d['budget']);set_num_threads(d['threads']);st=[];mem=[]
  for i,f in enumerate(a.structures+a.memory):
   e,z=read_xyz(f)
   if e!=els:raise ValueError('Atom mapping/order mismatch')
   (st if i<len(a.structures) else mem).append((f'input{i:03}',z))
  files={**d['files'],**{str(Path(f).resolve()):hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in a.structures+a.memory}};settings=dict(protocol=o.pid,input=d,files=files,network_options=[a.mesh,a.candidates,a.max_pairs,a.unrelaxed,len(st)],masses=m.tolist());job=ident(settings)
  if a.resume and (not (root/'job.json').exists() or json.loads((root/'job.json').read_text())['job']!=job):raise ValueError('Resume identity mismatch')
  dump(root/'job.json',dict(job=job,settings=settings));src=root/'source';src.mkdir(exist_ok=True)
  for i,(f,h) in enumerate(files.items()):
   dest=src/f'{i:03}_{Path(f).name}';shutil.copyfile(f,dest)
   if hashlib.sha256(dest.read_bytes()).hexdigest()!=h:raise RuntimeError('Source changed while copying')
  write_xyz(root/(label+'.input.xyz'),els,x,'ADTS R11 input')
  with threadpool_limits(limits=d['threads']):
   if st:
    r=network(o,st,m,root,d['gtol'],a.mesh,a.candidates,not a.unrelaxed,mem,d['geom_maxiter'],True,a.max_pairs);out.update(status=r['status'],n_nodes=len(r['nodes']),n_edges=len(r['edges']))
   elif d['task']=='sp':
    r=scf(els,x,**kw);out.update(E=r['E'],electronic=r,status='energy_converged')
   elif d['task']=='engrad':
    E,g=o.eg(x);out.update(E=E,gradient=g.tolist(),status='gradient_computed');np.savetxt(root/(label+'.grad'),g,header='Eh/bohr')
   elif d['task']=='opt':
    x,r=minimize_molecule(o,x,m,d['gtol'],maxcycles=d['geom_maxiter']);out.update(optimization=r,status='minimum_nuclear' if r['success'] else 'inconclusive',E=r['classification']['E'])
   elif d['task'] in ('freq','optts','connect','optts-connect'):
    if d['task'] in ('optts','optts-connect'):
     Q,_,_=chart(x,m);origin=x.copy();geom=lambda q:origin+(Q@q).reshape(origin.shape)
     def eg(q):E,g=o.eg(geom(q));return E,Q.T@g.ravel()
     H,_=hessian(eg,np.zeros(Q.shape[1]));v=np.linalg.eigh(H)[1][:,0];r=refine(eg,np.zeros(Q.shape[1]),v,gtol=d['gtol']*.1,maxiter=d['geom_maxiter']);x=geom(np.asarray(r['x']));out['refinement']=r
    c,mode=classify(o,x,m,d['gtol'],d['hess_step'],d['ctol']);out.update(classification=c,E=c['E'],status=c['kind']+'_nuclear' if c['stationary'] else 'inconclusive');np.savetxt(root/(label+'.freq'),c['frequencies_cm1'],header='cm^-1, negative imaginary convention; nuclear finite difference')
    if d['task'] in ('connect','optts-connect') and c['kind']=='index1':
     br=[descend(o,x,c,mode,m,s,step,d['gtol'],maxiter=d['branch_maxiter'],local_tol=tol) for step,tol in ((.18,.12),(.04,.06)) for s in (-1,1)];out['branches']=br;ok=all(t['status']=='minimum_recovered' for t in br) and all(same(np.array(br[i]['x']),br[i]['classification'],np.array(br[i+2]['x']),br[i+2]['classification']) and (len(br[i]['path'])!=len(br[i+2]['path']) or any(not np.array_equal(a['x'],b['x']) for a,b in zip(br[i]['path'],br[i+2]['path']))) for i in (0,1));out['status']='nuclear_connectivity' if ok else 'connectivity_inconclusive'
   else:raise ValueError('Use R7 PLAN for planning')
  if not st:write_xyz(root/(label+'.xyz'),els,x,out['status'])
  out.update(new_evaluations=o.calls,reused=o.reused)
 except Exception as e:out.update(status='incomplete',error=repr(e));(root/'error.traceback.txt').write_text(traceback.format_exc())
 finally:
  out['seconds']=time.monotonic()-t;dump(root/(label+'.json'),out);(root/(label+'.out')).write_text('ADTS v0.23\n'+json.dumps(out,indent=2,default=str)+'\n');lock.unlink(missing_ok=True);print(out['status'],out.get('error',''))
 return 0 if out['status'] in ('energy_converged','gradient_computed','minimum_nuclear','index1_nuclear','nuclear_connectivity','nuclear_network') else 2
if __name__=='__main__':sys.exit(main())
