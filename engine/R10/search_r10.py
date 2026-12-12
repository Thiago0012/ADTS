"""Native ADTS v0.22 exploratory endpoint/network runner (uses R9 electronic kernel)."""
import bootstrap_r10
import argparse,os,sys,hashlib,json,traceback
from pathlib import Path
import numpy as np
from input_r7 import parse,read_xyz
from resources_r7 import Resources,available
from search_r9 import OracleEG,ident,dump
from adts_el import MASS
from molecular_r10 import network
from numba import set_num_threads
from threadpoolctl import threadpool_limits

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('input');p.add_argument('structures',nargs='+');p.add_argument('--memory',nargs='*',default=[]);p.add_argument('--fixed-atom-order',required=True,action='store_true');p.add_argument('--out',required=True);p.add_argument('--mesh',type=int,default=13);p.add_argument('--candidates',type=int,default=3);p.add_argument('--maxiter',type=int,default=40);p.add_argument('--max-pairs',type=int);p.add_argument('--unrelaxed',action='store_true');p.add_argument('--no-connect',action='store_true');p.add_argument('--resume',action='store_true');a=p.parse_args()
 if len(a.structures)<2 or a.mesh<5 or a.candidates<1 or a.maxiter<1 or (a.max_pairs is not None and a.max_pairs<1):p.error('invalid search options')
 d=parse(a.input);root=Path(a.out);root.mkdir(exist_ok=True,parents=True);lock=root/'RUN.lock';fd=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY);os.close(fd)
 try:
  if not a.resume and any(f.name!='RUN.lock' for f in root.iterdir()):raise ValueError('Use empty directory or --resume')
  if d['task']!='sp' or d['backend']!='packed' or d['method'] not in ('hf','pbe','pbe0') or d['dispersion_s6'] is not None:raise ValueError('Requires native SP packed HF/PBE/PBE0, no D2')
  els=d['elements'];st=[];mem=[]
  for k,f in enumerate(a.structures+a.memory):
   e,x=read_xyz(f)
   if e!=els:raise ValueError('Atom order mismatch')
   (st if k<len(a.structures) else mem).append((f'input{k:03}',x))
  masses=np.array(d['masses'] if d['masses'] is not None else [MASS[e] for e in els]);res=Resources(d['memory_mib'],root/'scratch',d['block']);res.limit=min(res.limit,int(.8*available()));kw=dict(charge=d['charge'],mult=d['mult'],name=d['basis'],method=d['method'],grid=tuple(d['grid']),ax=d['ax'],omega=d['omega'],unrestricted=d['unrestricted'],dielectric=d['dielectric'],surface_n=d['surface_n'],chol_tol=d['chol_tol'],solver=d['solver'],maxiter=d['maxiter'],res=res)
  set_num_threads(d['threads']);o=OracleEG(els,kw,root,d['budget']);code={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in Path(__file__).parent.glob('*.py') if not p.name.startswith('test_')};settings=dict(protocol=o.pid,code=code,files=[hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in a.structures+a.memory],n_structures=len(st),mesh=a.mesh,candidates=a.candidates,maxiter=a.maxiter,gtol=d['gtol'],masses=masses.tolist(),max_pairs=a.max_pairs,relax=not a.unrelaxed,connect=not a.no_connect);job=ident(settings)
  if a.resume and (not (root/'job.json').exists() or json.loads((root/'job.json').read_text())['job']!=job):raise ValueError('Resume identity mismatch')
  dump(root/'job.json',dict(job=job,settings=settings,input=d));
  with threadpool_limits(limits=d['threads']):r=network(o,st,masses,root,d['gtol'],a.mesh,a.candidates,not a.unrelaxed,mem,a.maxiter,not a.no_connect,a.max_pairs)
  print(r['status'],o.calls,'new evaluations');return 0 if r['edges'] else 2
 except Exception as ex:traceback.print_exc();dump(root/'failure.json',dict(error=repr(ex),status='incomplete'));return 2
 finally:lock.unlink(missing_ok=True)
if __name__=='__main__':sys.exit(main())
