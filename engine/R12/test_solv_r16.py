"""GC2 and independent SASA term: actual Numba and native HF, no external engine."""
import bootstrap_r12
import argparse,json,tempfile,time
from pathlib import Path
import numpy as np
from scipy.special import erf
from scipy.spatial.transform import Rotation
from threadpoolctl import threadpool_limits
from numba import set_num_threads,config
from resources_r7 import Resources
from surface_r11 import sphere_exact
from cavity_r16 import Cavity
from solvent_r16 import SolvationField,explicit_gradient
from solvent_r15 import SolvationField as OldField,explicit_gradient as old_gradient
from nonpolar_r16 import nonpolar_energy,area_features
from basis_r7 import basis,Z
from gradient_r16 import gradient
from input_r16 import parse
ROT=[np.eye(3),Rotation.from_rotvec([.43,-.72,.31]).as_matrix(),Rotation.from_rotvec([-.86,.29,1.03]).as_matrix()]
K=627.509474
P=dict(schema='ADTS-SOLV-SASA-1',id='synthetic-regression-only',provenance='Arbitrary coefficients for testing; NOT physical calibration',probe_angstrom=.4,width_bohr=.25,points=590,radii_angstrom={'H':1.2,'O':1.52,'Si':2.1},gamma_kcal_mol_A2={'H':.05,'O':-.04,'Si':.02})

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--output',required=True);a=ap.parse_args();dest=Path(a.output);out={}
 def save():dest.write_text(json.dumps(out,indent=2,allow_nan=False))
 assert not config.DISABLE_JIT;set_num_threads(min(4,config.NUMBA_NUM_THREADS))
 with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=2):
  res=Resources(1400,td,128);td=Path(td);f=td/'a.inp';(td/'np.json').write_text(json.dumps(P));prefix='! HF STO-3G ENGRAD ';suffix='\n* xyz 0 1\nO 0 0 0\nH .957 0 0\nH -.24 .926 0\n*\n'
  for token,n,scheme in [('Water',200,'fibonacci'),('Water-GC2',590,'lebedev-gc2'),('Water-GC2-Tight',974,'lebedev-gc2')]:
   f.write_text(prefix+'ADTS-SOLV('+token+')'+suffix);d=parse(f);assert d['surface_n']==n and d['surface_scheme']==scheme
  f.write_text(prefix+'ADTS-SOLV(Water-GC2)\n%solvent\n nonpolar_file np.json\nend'+suffix);assert parse(f)['nonpolar']==P
  out['input']='PASS';save()
  out['sphere']=[]
  for n in (194,350,590,974):
   cav=Cavity(np.zeros((1,3)),np.array([3.]),n,res,'dense',scheme='lebedev-gc2')
   for frac in (0.,.5,.8):
    es=[]
    for R in ROT:
     loc=np.array([3*frac,0.,0.])@R.T;dist=np.linalg.norm(cav.p-loc,axis=1);v=erf(dist/(np.sqrt(2)*cav.s))/dist;q,err=cav.solve(-(1-1/78.4)*v);es.append(float(.5*v@q))
    exact=sphere_exact(3,3*frac,78.4);cond=-(1-1/78.4)/(6*(1-frac**2));out['sphere'].append(dict(n=n,offset=frac,E=es,exact=exact,scaled_conductor=cond,max_error_kcal=max(abs(np.array(es)-exact))*K,max_error_conductor_kcal=max(abs(np.array(es)-cond))*K,rotation_span_kcal=np.ptp(es)*K));save()
  print('sphere PASS',flush=True)
  els=['O','H','H'];x=np.array([[0.,0.,0.],[1.81,0.,0.],[-.45,1.75,0.]]);b=basis(tuple(els),'sto-3g');z=np.array([Z[e] for e in els],float);rng=np.random.default_rng(167);D=rng.normal(size=(len(b[0]),len(b[0])));D=(D+D.T)*.05
  def field(xx,solver='dense',scheme='lebedev-gc2',n=194,np_=P,typ=SolvationField):
   kw=dict(solver=solver,scheme=scheme,width=.25)
   if typ is SolvationField:kw['nonpolar']=np_
   return typ(els,xx,b,z,78.4,n,res,**kw)
  def energy(xx,DD=D,**kw):
   ff=field(xx,**kw)
   try:return ff.compute(DD)[0]
   finally:ff.close()
  # Legacy numerical contract.
  a0=field(x,scheme='fibonacci',n=200,np_=None,typ=OldField);a1=field(x,scheme='fibonacci',n=200,np_=None)
  try:
   e0,v0,_=a0.compute(D);e1,v1,_=a1.compute(D);g0=old_gradient(els,x,b,z,a0,D,200);g1=explicit_gradient(els,x,b,z,a1,D,200);out['legacy']=dict(energy_error=abs(e0-e1),fock_error=float(np.max(abs(v0-v1))),gradient_error=float(np.max(abs(g0-g1))));assert max(out['legacy'].values())<1e-11
  finally:a0.close();a1.close()
  save();print('legacy PASS',flush=True)
  # Explicit solvent derivative and AO potential at fixed AO coefficients.
  ff=field(x);fc=field(x,solver='cg')
  try:
   E,V,_=ff.compute(D);g=explicit_gradient(els,x,b,z,ff,D,194);Ec,Vc,_=fc.compute(D);gc=explicit_gradient(els,x,b,z,fc,D,194);h=1e-4;fd=np.empty_like(x)
   for i in range(x.size):
    dx=np.zeros_like(x);dx.flat[i]=h;fd.flat[i]=(energy(x+dx)-energy(x-dx))/(2*h)
   delta=rng.normal(size=D.shape);delta=(delta+delta.T)/2;delta*=.01;dv=(ff.compute(D+h*delta)[0]-ff.compute(D-h*delta)[0])/(2*h);evar=float(np.sum(V*delta))
   out['fixed_density']=dict(fd_error=float(np.max(abs(fd-g))),fock_variation_error=abs(dv-evar),dense_cg_energy_error=abs(E-Ec),dense_cg_gradient_error=float(np.max(abs(g-gc))),translation=float(np.max(abs(g.sum(0)))));assert out['fixed_density']['fd_error']<2e-6 and out['fixed_density']['fock_variation_error']<1e-7 and out['fixed_density']['dense_cg_gradient_error']<1e-8
  finally:ff.close();fc.close()
  save();print('fixed density PASS',out['fixed_density'],flush=True)
  E,g,areas=nonpolar_energy(els,x,P);h=1e-4;fd=np.empty_like(x)
  for i in range(x.size):
   dx=np.zeros_like(x);dx.flat[i]=h;fd.flat[i]=(nonpolar_energy(els,x+dx,P)[0]-nonpolar_energy(els,x-dx,P)[0])/(2*h)
  iso,_=area_features(['O'],np.zeros((1,3)),P);out['nonpolar']=dict(fd_error=float(np.max(abs(fd-g))),translation=float(np.max(abs(g.sum(0)))),isolated_area_error=float(abs(iso[0]-4*np.pi*(1.52+.4)**2)),synthetic_E=E,areas_A2=areas.tolist());assert out['nonpolar']['fd_error']<1e-8 and out['nonpolar']['isolated_area_error']<1e-10;save();print('SASA PASS',flush=True)
  systems={'H2O':(els,x,0),'OH-':(['O','H'],np.array([[0.,0.,0.],[1.83,0.,0.]]),-1),'SiH4':(['Si','H','H','H','H'],np.vstack(([0.,0.,0.],np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])*2.80/np.sqrt(3))),0)}
  out['molecular']={}
  for label,(els,x,charge) in systems.items():
   records=[];out['molecular'][label]=records
   for n in (590,974):
    es=[];gs=[];pol=[];ts=[]
    for R in ROT:
     t=time.perf_counter();o,g=gradient(els,x@R.T,charge=charge,name='sto-3g',method='hf',res=res,chol_tol=1e-10,dielectric=78.4,surface_n=n,surface_scheme='lebedev-gc2');es.append(o['E']);gs.append((g@R).tolist());pol.append(o['solvation_electrostatic']);ts.append(time.perf_counter()-t)
    records.append(dict(n=n,E=es,polar_E=pol,gradient=gs,rotation_span_kcal=np.ptp(es)*K,rotation_gradient_max_Eh_bohr=float(np.max(abs(np.array(gs)-gs[0]))),time_s=ts));save();print(label,n,records[-1]['rotation_span_kcal'],records[-1]['rotation_gradient_max_Eh_bohr'],flush=True)
   records[0]['delta_tight_kcal']=abs(records[0]['E'][0]-records[1]['E'][0])*K;records[0]['gradient_delta_tight']=float(np.max(abs(np.array(records[0]['gradient'][0])-records[1]['gradient'][0])));save()
if __name__=='__main__':main()
