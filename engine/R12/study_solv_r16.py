"""GC1 quadrature characterization, no external quantum engine. JSON results."""
import bootstrap_r12
import numpy as np, json, time, tempfile, argparse
from pathlib import Path
from scipy.spatial.transform import Rotation
from scipy.special import erf
from threadpoolctl import threadpool_limits
from numba import set_num_threads,config
from resources_r7 import Resources
from solvent_r12 import Cavity
from surface_r11 import sphere_exact
from engine_r15 import scf
from gradient_r15 import gradient
GRIDS=[('fibonacci',200),('lebedev',194),('lebedev',350),('lebedev',590),('lebedev',974)]
ROT=[np.eye(3),Rotation.from_rotvec([.43,-.72,.31]).as_matrix(),Rotation.from_rotvec([-.86,.29,1.03]).as_matrix()]
HARTREE=627.509474

def main():
 p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out={};dest=Path(a.output)
 def save():dest.write_text(json.dumps(out,indent=2,allow_nan=False))
 set_num_threads(min(4,config.NUMBA_NUM_THREADS))
 with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=2):
  res=Resources(1400,td,128)
  sphere=[];out['sphere']=sphere
  for scheme,n in GRIDS:
   cav=Cavity(np.zeros((1,3)),np.array([3.]),n,res,'dense',scheme=scheme)
   for frac in (0.,.5,.8):
    es=[]
    for R in ROT:
     loc=np.array([3*frac,0.,0.])@R.T;dist=np.linalg.norm(cav.p-loc,axis=1);v=erf(dist/(np.sqrt(2)*cav.s))/dist
     q,err=cav.solve(-(1-1/78.4)*v);es.append(float(.5*v@q))
    exact=sphere_exact(3,3*frac,78.4);sphere.append(dict(scheme=scheme,n=n,offset=frac,E=es,exact=exact,max_error_kcal=max(abs(np.array(es)-exact))*HARTREE,rotation_span_kcal=np.ptp(es)*HARTREE));save()
   print('sphere',scheme,n,flush=True)
  systems={'H2O':(['O','H','H'],np.array([[0.,0.,0.],[1.81,0.,0.],[-.45,1.75,0.]]),0), 'OH-':(['O','H'],np.array([[0.,0.,0.],[1.83,0.,0.]]),-1),'SiH4':(['Si','H','H','H','H'],np.vstack(([0.,0.,0.],np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])*2.80/np.sqrt(3))),0)}
  out['molecular']={}
  for label,(els,x,charge) in systems.items():
   records=[];out['molecular'][label]=records
   gas=scf(els,x,charge=charge,name='sto-3g',method='hf',res=res,chol_tol=1e-10)['E']
   for scheme,n in GRIDS:
    es=[];gs=[];pol=[];ts=[]
    for R in ROT:
     start=time.perf_counter();o,g=gradient(els,x@R.T,charge=charge,name='sto-3g',method='hf',res=res,chol_tol=1e-10,dielectric=78.4,surface_n=n,surface_scheme=scheme);es.append(o['E']);gs.append((g@R).tolist());pol.append(o['solvation_electrostatic']);ts.append(time.perf_counter()-start)
    records.append(dict(scheme=scheme,n=n,E=es,gas_E=gas,transfer_fixed_geometry_kcal=(es[0]-gas)*HARTREE,polar_E=pol,gradient=gs,rotation_span_kcal=np.ptp(es)*HARTREE,rotation_gradient_max_Eh_bohr=float(np.max(abs(np.array(gs)-gs[0]))),time_s=ts));save();print(label,scheme,n,records[-1]['rotation_span_kcal'],records[-1]['rotation_gradient_max_Eh_bohr'],flush=True)
   for r in records:
    r['delta_last_grid_kcal']=abs(r['E'][0]-records[-1]['E'][0])*HARTREE;r['gradient_delta_last_grid']=float(np.max(abs(np.array(r['gradient'][0])-records[-1]['gradient'][0])))
   save()
if __name__=='__main__':main()
