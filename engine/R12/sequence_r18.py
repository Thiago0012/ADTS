"""Real archived R/TS geometries; interpolation is not an IRC. HF or PBE0/STO-3G smoke qualification."""
import bootstrap_r12
import argparse,json,tempfile,time
from pathlib import Path
import numpy as np
from engine_r18 import scf
from memory_r18 import PersistentMemory
from input_r18 import read_xyz
from resources_r7 import Resources
from numba import set_num_threads
from threadpoolctl import threadpool_limits

def main():
 p=argparse.ArgumentParser();p.add_argument('--method',choices=('hf','pbe0'),default='hf');p.add_argument('--threads',type=int,default=4);p.add_argument('--basis',default='sto-3g');p.add_argument('--water',action='store_true');a=p.parse_args();set_num_threads(a.threads)
 root=Path(__file__).resolve().parents[1]/'R7_base/examples/routes';els,rc=read_xyz(root/'C_TS1_R.xyz');els2,ts=read_xyz(root/'C_TS1_T.xyz');assert els==els2
 with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
  r=Resources(1800,td,128);m=PersistentMemory(Path(td)/'orb',f'{a.method}-{a.basis}-{a.water}')
  kw=dict(charge=-1,method=a.method,name=a.basis,grid=(30,12,24),res=r,chol_tol=1e-8)
  if a.water:kw.update(dielectric=78.4,surface_n=200)
  for label,x in [('near_TS_interpolation',.08*rc+.92*ts),('archived_TS',ts)]:
   t=time.monotonic();b=scf(els,x,orbital_seed=m.nearest(x),on_orbitals=m.remember,**kw);print(json.dumps(dict(label=label,mode='warm_or_initial',E=b['E'],iterations=b['iterations'],wall_s=time.monotonic()-t,residual=b['residual'],guess=b['scf_control']['guess'],overlap=b['scf_control'].get('occupied_overlap_fraction'),fock_calls=b['scf_control']['timings']['fock_calls'],method=a.method,basis=a.basis,water=a.water)),flush=True)
   if label=='archived_TS':
    t=time.monotonic();c=scf(els,x,**kw);print(json.dumps(dict(label=label,mode='independent_core',E=c['E'],iterations=c['iterations'],wall_s=time.monotonic()-t,residual=c['residual'],energy_difference=abs(c['E']-b['E']),fock_calls=c['scf_control']['timings']['fock_calls'],method=a.method,basis=a.basis,water=a.water)),flush=True)
    assert abs(c['E']-b['E'])<1e-8
   m=PersistentMemory(Path(td)/'orb',f'{a.method}-{a.basis}-{a.water}') # restart memory from disk
if __name__=='__main__':main()
