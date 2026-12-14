"""Reproduce near-TS continuation at native HF/STO-3G on archived real geometry.
Optional --seed is ONLY a converged reference produced by sequence_r18.py.
"""
import bootstrap_r12
import argparse,time,json,tempfile
from pathlib import Path
import numpy as np
from engine_r18 import scf
from input_r18 import read_xyz
from resources_r7 import Resources
from memory_r18 import PersistentMemory
from numba import set_num_threads
from threadpoolctl import threadpool_limits

def main():
 p=argparse.ArgumentParser();p.add_argument('--seed');p.add_argument('--method',choices=['hf','pbe0'],default='hf');p.add_argument('--water',action='store_true');p.add_argument('--fragment',action='store_true');a=p.parse_args();set_num_threads(4)
 root=Path(__file__).resolve().parents[1]/'R7_base/examples/routes';els,rc=read_xyz(root/'C_TS1_R.xyz');els2,ts=read_xyz(root/'C_TS1_T.xyz');assert els==els2
 if a.fragment:
  ids=[8,9,10,11,12,13,14,16];els=[els[i] for i in ids];rc=rc[ids];ts=ts[ids]
 near=.08*rc+.92*ts
 with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
  r=Resources(1800,td,128);m=PersistentMemory(Path(td)/'orb','qualification');kw=dict(charge=-1,method=a.method,name='sto-3g',grid=(30,12,24),res=r,chol_tol=1e-8)
  if a.water:kw.update(dielectric=78.4,surface_n=74)
  def run(label,x,seed=None):
   t=time.monotonic();out=scf(els,x,orbital_seed=seed,on_orbitals=m.remember,**kw);c=out['scf_control'];print(json.dumps(dict(label=label,method=a.method,basis='sto-3g',water=a.water,fragment=a.fragment,E=out['E'],iterations=out['iterations'],fock_calls=c['timings']['fock_calls'],residual=out['residual'],guess=c['guess'],transport=c.get('transport_kind'),transport_reason=c.get('transport_reason'),overlap=c.get('occupied_overlap_fraction'),wall_s=time.monotonic()-t)),flush=True);return out
  if a.seed:
   with np.load(a.seed,allow_pickle=False) as d:
    assert np.array_equal(d['x'],near) or np.max(abs(d['x']-near))<1e-12
    seed=(d['x'],(d['ca'],d['cb']))
  else:run('near_TS_interpolation',near);seed=m.nearest(near)
  b=run('archived_TS_warm',ts,seed);c=run('archived_TS_cold',ts);err=abs(b['E']-c['E']);print(json.dumps(dict(energy_difference=err,status='PASS' if err<1e-8 else 'ROOT_DISAGREEMENT')),flush=True)
  assert err<1e-8
if __name__=='__main__':main()
