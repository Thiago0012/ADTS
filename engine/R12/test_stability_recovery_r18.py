"""Explicit broken-symmetry restart in HF; never silently switch restricted DFT."""
import bootstrap_r12
import numpy as np,json,tempfile
from engine_r18 import scf
from resources_r7 import Resources
from numba import set_num_threads
set_num_threads(2)
with tempfile.TemporaryDirectory() as td:
 r=Resources(800,td,128);x=np.array([[0.,0.,0.],[0.,0.,4.]])
 a,d=scf(['H','H'],x,method='hf',res=r,stability_check=True,details=True)
 try:
  c=d['C'][0];v=c[:,0];w=c[:,1];theta=.3;pa=np.cos(theta)*v+np.sin(theta)*w;pb=np.cos(theta)*v-np.sin(theta)*w;P=np.array([np.outer(pa,pa),np.outer(pb,pb)])
 finally:d['g'].close()
 b=scf(['H','H'],x,method='hf',res=r,initial_density=P,scf_mode='secondorder',stability_check=True)
 print(json.dumps(dict(test='H2_broken_symmetry',restricted_E=a['E'],restricted_S2=a['S2'],restricted_stability=a['scf_control']['stability'],restart_E=b['E'],restart_S2=b['S2'],restart_residual=b['residual'],restart_stability=b['scf_control']['stability'],trust_region_used=b['scf_control']['trust_region_used'],fock_calls=b['scf_control']['timings']['fock_calls'])),flush=True)
 assert b['E']<a['E']-1e-3 and b['scf_control']['stability']['status']=='LOCALLY_STABLE_TESTED_SPACE'
