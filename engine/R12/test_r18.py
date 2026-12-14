import bootstrap_r12
import numpy as np,json,tempfile,time
from resources_r7 import Resources
from engine_r18 import scf
from engine_r17 import scf as old
from gradient_r18 import gradient
from scf_control_r17 import OrbitalMemory
from scipy.spatial.transform import Rotation
from pathlib import Path
from input_r18 import read_xyz
from numba import set_num_threads
from threadpoolctl import threadpool_limits

def log(**kw):print(json.dumps(kw),flush=True)
def main():
 set_num_threads(4)
 with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
  r=Resources(1800,td,128)
  for dist in (1.4,4.0,6.0):
   x=np.array([[0.,0.,0.],[0.,0.,dist]]);a=scf(['H','H'],x,method='hf',res=r,stability_check=True,chol_tol=1e-9);log(test='H2_stability',distance=dist,E=a['E'],stability=a['scf_control']['stability'],residual=a['residual'])
  x=np.array([[0.,0.,0.],[1.82,.13,.05]]);kw=dict(charge=-1,method='pbe0',name='sto-3g',grid=(30,12,24),res=r,chol_tol=1e-9,dielectric=78.4,surface_n=74)
  a=old(['O','H'],x,**kw);b=scf(['O','H'],x,scf_mode='secondorder',stability_check=True,**kw);log(test='OH_trust',old_E=a['E'],new_E=b['E'],residual=b['residual'],control=b['scf_control']);assert abs(a['E']-b['E'])<1e-8 and b['scf_control']['trust_region_used']
  rot=Rotation.from_rotvec([.31,.57,-.23]).as_matrix();prev=None
  for grid in ((75,41,1),(100,65,1),(120,77,1)):
   kw=dict(charge=-1,method='pbe0',name='sto-3g',grid=grid,res=r,chol_tol=1e-9)
   a,g=gradient(['O','H'],x,**kw);b,h=gradient(['O','H'],x@rot.T,**kw);log(test='OH_grid',grid=grid,E=a['E'],rotation_E=abs(a['E']-b['E']),rotation_g=float(np.max(abs(g-h@rot))),adjacent_g=float(np.max(abs(g-prev))) if prev is not None else None);prev=g
  root=Path(__file__).resolve().parents[1]/'R7_base/examples/routes';els,rc=read_xyz(root/'C_TS1_R.xyz');els2,ts=read_xyz(root/'C_TS1_T.xyz');assert els==els2
  m=OrbitalMemory();delta=ts-rc;n=max(1,int(np.ceil(np.max(np.linalg.norm(delta,axis=1))/.20)))
  for t in np.linspace(0,1,n+1):
   xx=rc+t*delta;kw=dict(charge=-1,method='hf',name='sto-3g',res=r,chol_tol=1e-8);t0=time.monotonic();b=scf(els,xx,orbital_seed=m.nearest(xx),on_orbitals=m.remember,**kw);warm=time.monotonic()-t0;t0=time.monotonic();a=old(els,xx,**kw);cold=time.monotonic()-t0;log(test='silicate_real_sequence',fraction=float(t),E_cold=a['E'],E_warm=b['E'],cold_iter=a['iterations'],warm_iter=b['iterations'],cold_s=cold,warm_s=warm,residual=b['residual'],guess=b['scf_control']['guess'],error=abs(a['E']-b['E']));assert abs(a['E']-b['E'])<1e-8
if __name__=='__main__':main()
