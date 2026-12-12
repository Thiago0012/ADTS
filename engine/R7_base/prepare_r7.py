"""Portfolio to native ADTS jobs, fixed atom mapping; never uses TS reference RMSD."""
import sys,argparse,hashlib,json,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parent;R6=ROOT.parent/'ADTS_Motor_Integrado_v0.18';sys.path[:0]=[str(R6),str(R6/'ADTS_Motor_Independente_v0.17')]
import numpy as np
from input_r7 import read_xyz,write_xyz,parse,sha
from paths_r7 import align,distance
from portfolio_r6 import screen

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('reactant');p.add_argument('product');p.add_argument('--charge',required=True,type=int);p.add_argument('--multiplicity',required=True,type=int);p.add_argument('--memory',nargs='*',default=[]);p.add_argument('--fixed-atom-order',action='store_true');p.add_argument('--out',required=True);p.add_argument('--method',choices=['cndo-g','hf','pbe','pbe0'],default='pbe0');p.add_argument('--basis',default='6-31+g(d,p)-6d');p.add_argument('--backend',choices=['packed','legacy','semi'],default='packed');p.add_argument('--task',choices=['sp','engrad','optts-connect'],default='sp');p.add_argument('--dielectric',type=float);p.add_argument('--surface-n',type=int,default=200);p.add_argument('--memory-mib',type=int,default=8192);p.add_argument('--threads',type=int,default=8);p.add_argument('--budget',type=int,default=3000);p.add_argument('--diversity',type=int,default=3);a=p.parse_args();e,x=read_xyz(a.reactant);ep,y=read_xyz(a.product)
 if not a.fixed_atom_order or e!=ep:raise ValueError('Explicit fixed mapping required')
 if a.task=='optts-connect' and a.dielectric is not None:raise ValueError('Continuum TS certification not approved')
 if a.diversity<1:raise ValueError('Positive diversity budget required')
 y=align(x,y);out=Path(a.out).resolve();out.mkdir(parents=True,exist_ok=False);write_xyz(out/'reactant.xyz',e,x,'Reactant; explicit fixed mapping');write_xyz(out/'product.xyz',e,y,'Product; aligned to reactant');props=[(f'linear{i:02}','endpoints',(1-t)*x+t*y,dict(t=float(t))) for i,t in enumerate(np.linspace(.1,.9,9),1)];inputs=[dict(path=a.reactant,sha256=sha(a.reactant)),dict(path=a.product,sha256=sha(a.product))]
 (out/'memory').mkdir()
 for i,f in enumerate(a.memory):
  ef,z=read_xyz(f)
  if ef!=e:raise ValueError('Memory atom mapping/order incompatible: '+f)
  target=out/'memory'/f'{i:03}.xyz';shutil.copyfile(f,target);h=sha(target);inputs.append(dict(path=f,sha256=h,copy=str(target.relative_to(out))));props.append((f'memory{i:03}','memory',z,dict(file=str(target.relative_to(out)),sha256=h)))
 # If semiempirical screening is unavailable for an element, keep geometry-only diversity, do not fabricate energies.
 try:r=screen(e,x,y,props,a.charge,a.multiplicity,out/'screen',orca_export=False);candidates=[dict(v) for v in r['selected']];pool=[v for v in r['all'] if 'E'in v];screen_error=None
 except Exception as ex:
  candidates=[];pool=[dict(name=n,kind=k,x=z.tolist(),origin=o) for n,k,z,o in props];screen_error=str(ex)
 # Pick diverse candidates independent of predicted energies; preserve the midpoint anchor.
 choices=[]
 if pool:
  seed=next((v for v in pool if v['name']=='linear05'),pool[0]);choices=[seed]
  while len(choices)<min(a.diversity,len(pool)):
   choices.append(max((v for v in pool if v['name'] not in {w['name'] for w in choices}),key=lambda v:min(distance(np.array(v['x']),np.array(w['x']))[0] for w in choices)))
 for v in choices:
  match=next((w for w in candidates if distance(np.array(v['x']),np.array(w['x']))[0]<.015),None)
  if match:match.setdefault('reasons',[]).append('diversity')
  else:candidates.append(dict(v,reasons=['diversity']))
 jobs=[];(out/'jobs').mkdir()
 for i,v in enumerate(candidates):
  d=out/'jobs'/f'{i:03}_{v["name"]}';d.mkdir();write_xyz(d/'guess.xyz',e,np.array(v['x']),'Exploratory geometry, not TS');solv='' if a.dielectric is None else f'%solvent\n  dielectric {a.dielectric}\n  surface_n {a.surface_n}\nend\n';inp=d/'job.inp';inp.write_text(f'! {a.method} {a.basis} {a.task}\n%method\n  backend {a.backend}\nend\n%resources\n  memory_mib {a.memory_mib}\n  threads {a.threads}\n  budget {a.budget}\nend\n'+solv+f'* xyzfile {a.charge} {a.multiplicity} guess.xyz\nendpoint reactant ../../reactant.xyz\nendpoint product ../../product.xyz\n');parse(inp);jobs.append(dict(input=str(inp.relative_to(out)),geometry_sha256=sha(d/'guess.xyz'),kind=v['kind'],reasons=v.get('reasons',[]),source=v.get('origin'),screen_E=v.get('E'),screen_gradient=v.get('full_gradient')))
 (out/'batch.json').write_text(json.dumps(dict(version='0.19',inputs=inputs,screen_model='CNDO-G gas exploratory',screen_error=screen_error,selection='separate origin/energy/perpendicular force and geometric diversity',jobs=jobs,warning='Candidates are not certified TS; no reference TS used'),indent=2));(out/'jobs.list').write_text(''.join(j['input']+'\n' for j in jobs));print(len(jobs),'native jobs prepared; no refinement performed')
if __name__=='__main__':main()
