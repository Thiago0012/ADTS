"""ADTS v0.16 R4 experimental options; legacy CLI remains unchanged."""
import argparse,json,hashlib,sys
from pathlib import Path
import numpy as np
from adts_el import read_xyz
from semiempirical_r4 import scf_valence
from engine_r4 import scf
from state_tools_r4 import lowest
from stability_r4 import analyze
from solvent_derivative_r4 import gradient_audit
from basis_data import BASES

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('operation',choices=['semi-energy','semi-gradient','stability','smooth-energy','smooth-gradient']);p.add_argument('xyz');p.add_argument('--charge',type=int,default=0);p.add_argument('--multiplicity',type=int,default=1);p.add_argument('--method',choices=['hf','lda','pbe'],default='hf');p.add_argument('--basis',choices=list(BASES),default='sto-3g');p.add_argument('--eri',choices=['dense','chol'],default='dense');p.add_argument('--surface-n',type=int,default=200);p.add_argument('--dielectric',type=float,default=78.4);p.add_argument('--grids',type=int,nargs=2,default=(50,100));p.add_argument('--budget',type=int,default=200);p.add_argument('--follow',action='store_true');p.add_argument('--output',required=True);a=p.parse_args()
 out=dict(version='0.16-R4',operation=a.operation,status='inconclusive',reference_eligible=False,charge=a.charge,multiplicity=a.multiplicity,units=dict(x='bohr',E='Eh',gradient='Eh/bohr'),settings=dict(method=a.method,basis=a.basis,eri=a.eri,dielectric=a.dielectric,surface_n=a.surface_n,grids=a.grids,budget=a.budget))
 try:
  el,x=read_xyz(a.xyz);out.update(input_sha256=hashlib.sha256(Path(a.xyz).read_bytes()).hexdigest(),elements=el,x=x.tolist())
  if a.operation.startswith('semi-'):
   calls=0
   def e(v):
    nonlocal calls
    if calls>=a.budget:raise RuntimeError('Evaluation budget exhausted')
    calls+=1;return scf_valence(el,v,a.charge,a.multiplicity)
   out['electronic']=e(x)
   if a.operation=='semi-gradient':
    v=x.ravel();Gs=[]
    for h in (.002,.001):Gs.append(np.array([(e(v+d)['E']-e(v-d)['E'])/(2*h) for d in h*np.eye(len(v))]))
    out.update(gradient=Gs[-1].reshape(x.shape).tolist(),gradient_step_difference=float(np.max(abs(Gs[1]-Gs[0]))))
   out['evaluations']=calls
  elif a.operation=='stability':
   if a.method!='hf':raise ValueError('Only real HF stability implemented')
   if a.follow:
    if a.eri!='dense':raise ValueError('Following modes currently uses dense HF')
    out['stability']=analyze(el,x,a.charge,a.multiplicity,a.basis,follow=True)
   else:
    b,d=scf(el,x,a.charge,a.multiplicity,a.basis,'hf',eri=a.eri,details=True);out['electronic']=b;out['stability']=lowest(b,d)
  elif a.operation=='smooth-energy':out['electronic']=scf(el,x,a.charge,a.multiplicity,a.basis,a.method,eri=a.eri,dielectric=a.dielectric,surface_n=a.surface_n)
  else:
   if a.eri!='dense':raise ValueError('Solvent gradient audit currently uses dense integrals')
   out['audit']=gradient_audit(el,x,a.charge,a.multiplicity,a.basis,a.method,a.dielectric,tuple(a.grids),budget=a.budget)
  out['status']='experimental_result'
 except Exception as e:out['error']=str(e)
 Path(a.output).write_text(json.dumps(out,indent=2,allow_nan=False));print(out['status'],out.get('error',''));return 0 if out['status']=='experimental_result' else 2
if __name__=='__main__':sys.exit(main())
