#!/usr/bin/env python3
"""Native SP/ENGRAD on the integrated compact R9 engine, with R7 .inp syntax.
Search multiple structures with search_r9.py. Earlier native runner remains available.
"""
import bootstrap
import argparse,sys,os,json,time,hashlib,shutil
from pathlib import Path
import numpy as np
from input_r7 import parse,write_xyz
from resources_r7 import Resources,available
from engine_r9 import scf
from gradient_r9 import gradient
from search_r9 import dump

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('input');p.add_argument('--out',required=True);a=p.parse_args();d=parse(a.input);root=Path(a.out);root.mkdir(parents=True,exist_ok=False);label=Path(a.input).stem;t=time.monotonic();out=dict(version='0.21',status='incomplete',task=d['task'],units={'E':'Eh','gradient':'Eh/bohr','xyz':'angstrom'})
 try:
  if d['task'] not in ('sp','engrad') or d['backend']!='packed' or d['method'] not in ('hf','pbe','pbe0') or d['dispersion_s6'] is not None:raise ValueError('R9 native SP/ENGRAD only, packed HF/PBE/PBE0, no D2. Use R7 for other supported jobs.')
  src=root/'source';src.mkdir()
  for i,(f,h) in enumerate(d['files'].items()):
   dst=src/f'{i:02d}_{Path(f).name}';shutil.copyfile(f,dst)
   if hashlib.sha256(dst.read_bytes()).hexdigest()!=h:raise RuntimeError('Input changed while copying')
  x=np.array(d['geometry']);e=d['elements'];res=Resources(d['memory_mib'],root/'scratch',d['block']);res.limit=min(res.limit,int(.8*available()));kw=dict(charge=d['charge'],mult=d['mult'],name=d['basis'],method=d['method'],grid=tuple(d['grid']),ax=d['ax'],unrestricted=d['unrestricted'],omega=d['omega'],dielectric=d['dielectric'],surface_n=d['surface_n'],chol_tol=d['chol_tol'],solver=d['solver'],maxiter=d['maxiter'],radii=d['radii'],res=res)
  from numba import set_num_threads
  from threadpoolctl import threadpool_limits
  set_num_threads(d['threads']);write_xyz(root/(label+'.input.xyz'),e,x,'Native ADTS input')
  with threadpool_limits(limits=d['threads']):
   if d['task']=='engrad':
    o,g=gradient(e,x,**kw);np.savetxt(root/(label+'.grad'),g,header='ADTS v0.21 Cartesian gradient Eh/bohr');out.update(electronic=o,gradient=g.tolist(),gradient_norm=float(np.linalg.norm(g)),status='gradient_computed')
   else:o=scf(e,x,**kw);out.update(electronic=o,status='energy_converged')
  out['E']=o['E'];write_xyz(root/(label+'.xyz'),e,x,f'ADTS E={o["E"]:.12f} Eh')
 except Exception as ex:
  import traceback;out['error']=repr(ex);(root/'error.traceback.txt').write_text(traceback.format_exc())
 finally:
  out['seconds']=time.monotonic()-t;out['settings']=d;dump(root/(label+'.json'),out);(root/(label+'.out')).write_text('ADTS v0.21 R9 native calculation\n'+json.dumps(out,indent=2,default=str)+'\nFINAL STATUS: '+out['status']+'\n');print(out['status'],out.get('E'),out.get('error',''))
 return 0 if out['status']!='incomplete' else 2
if __name__=='__main__':sys.exit(main())
