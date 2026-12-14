"""Strict native ADTS text input. Deliberately not a general ORCA parser."""
import shlex,json,hashlib,math,re
from solvent_r16 import WATER,WATER_PROFILE,effective_profile
from nonpolar_r16 import validate_profile
from surface_r16 import ORDERS
from pathlib import Path
import numpy as np
from basis_r7 import Z,BASES,load_bse,PROVENANCE,basis
A=.529177210903

def read_xyz(p):
 lines=Path(p).read_text().splitlines();n=int(lines[0]);rows=[r.split() for r in lines[2:] if r.strip()]
 if n<1 or len(rows)!=n:raise ValueError('Single XYZ structure required')
 return coords(rows)
def coords(rows):
 if not rows:raise ValueError('Empty geometry')
 if any(len(r)!=4 for r in rows):raise ValueError('Expected element x y z')
 e=[r[0].capitalize() for r in rows];x=np.array([[float(v) for v in r[1:]] for r in rows])/A
 if any(a not in Z for a in e) or not np.isfinite(x).all():raise ValueError('Invalid element or coordinates')
 return e,x

def write_xyz(p,e,x,comment):
 Path(p).write_text(xyz_text(e,x,comment))
def xyz_text(e,x,comment):return f'{len(e)}\n{comment}\n'+''.join(f'{a:2s} '+ ' '.join(f'{v*A:.12f}' for v in r)+'\n' for a,r in zip(e,x))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
DEFAULT=dict(backend='packed',grid=[30,12,24],memory_mib=None,threads=1,block=256,budget=1000,maxiter=160,geom_maxiter=30,gtol=1e-5,ctol=1e-6,fd_step=.001,hess_step=.003,chol_tol=1e-8,dielectric=None,surface_n=200,solver='auto',surface_scheme='fibonacci',surface_width=.25,surface_gamma=0.,dispersion_s6=None,unrestricted=False,ax=.25,omega=.3,branch_step=.12,branch_maxiter=80,branch_displacement=.10)
TYPES={'resources':{'memory_mib':int,'threads':int,'block':int,'budget':int},'scf':{'maxiter':int,'chol_tol':float,'ax':float,'omega':float,'unrestricted':lambda s:{'true':True,'false':False}[s.lower()]},'grid':{'grid':lambda s:[int(v) for v in s.split(',')]},'solvent':{'dielectric':float,'surface_n':int,'solver':str,'radii_file':str,'surface_scheme':str,'surface_width':float,'surface_gamma':float},'geom':{'geom_maxiter':int,'gtol':float,'ctol':float,'fd_step':float,'hess_step':float,'branch_step':float,'branch_maxiter':int,'branch_displacement':float,'masses_file':str},'method':{'backend':str,'dispersion_s6':float,'basis_file':str}}
TYPES['search']={'reactant':str,'product':str,'structures':lambda s:s.split(','),'memory':lambda s:s.split(','),'fixed_atom_order':lambda s:{'true':True,'false':False}[s.lower()],'mesh':int,'candidates':int,'max_pairs':int,'relax':lambda s:{'true':True,'false':False}[s.lower()]}
TYPES['pal']={'nprocs':int}
TYPES['method'].update(dispersion=str,dispersion_atm=lambda s:{'true':True,'false':False}[s.lower()])
DEFAULT.update(dispersion='none',dispersion_atm=False)
TYPES['geom'].update(surrogate=lambda s:{'true':True,'false':False}[s.lower()],trust_radius=float,mode_directions=int,branch_integrator=str,path_agreement_tol=float)
TYPES['eri']={'adjoint':str,'derivative_budget':float,'pivots_file':str}
TYPES['solvent'].update(model=str,solvent=str,nonpolar_file=str)
def parse(p):
 p=Path(p).resolve();d=DEFAULT.copy();d.update(surrogate=False,trust_radius=.3,mode_directions=0,branch_integrator="ab2",path_agreement_tol=.02);head=None;shortcut=None;scf_mode="adaptive";grid_cache=True;stability_check=False;grid_profile=None;geom=None;refs={};block=None;seen=set();files={str(p):sha(p)}
 lines=p.read_text().splitlines();i=0
 while i<len(lines):
  a=shlex.split(lines[i],comments=True);i+=1
  if not a:continue
  k=a[0].lower()
  if block:
   if a==['end']:block=None;continue
   if len(a)!=2 or k not in TYPES[block] or k in seen:raise ValueError('Unknown/duplicate setting: '+str(a))
   d[k]=TYPES[block][k](a[1]);seen.add(k);continue
  if k=='!':
   if head:raise ValueError('Use one ! METHOD BASIS TASK [ADTS-SOLV(Water|Water-GC2|Water-GC2-Tight)] line')
   tokens=[v.lower() for v in a[1:]]
   controls=[v for v in tokens if v in ("tightscf","adaptivescf","legacyscf","nogridcache","secondorderscf","scfstability","gridlebedev","gridlebedevtight")]
   if len(controls)!=len(set(controls)) or len(set(controls)&{"tightscf","adaptivescf","legacyscf","secondorderscf"})>1:raise ValueError("Conflicting SCF keywords")
   scf_mode="legacy" if "legacyscf" in controls else "secondorder" if "secondorderscf" in controls else "adaptive";grid_cache="nogridcache" not in controls and scf_mode!="legacy"
   stability_check="scfstability" in controls
   if "gridlebedev" in controls and "gridlebedevtight" in controls:raise ValueError('Conflicting grid profiles')
   grid_profile=(75,41,1) if "gridlebedev" in controls else (100,65,1) if "gridlebedevtight" in controls else None
   tokens=[v for v in tokens if v not in controls]
   sol=[v for v in tokens if v.startswith('adts-solv(')]
   if sol:
    if len(sol)!=1 or sol[0] not in ('adts-solv(water)','adts-solv(water-gc2)','adts-solv(water-gc2-tight)'):raise ValueError('Choose ADTS-SOLV(Water), ADTS-SOLV(Water-GC2) or ADTS-SOLV(Water-GC2-Tight)')
    shortcut=sol[0];tokens.remove(sol[0])
   if len(tokens)!=3:raise ValueError('Use ! METHOD BASIS TASK [ADTS-SOLV(Water|Water-GC2|Water-GC2-Tight)]')
   head=tokens
  elif k=='%maxcore':
   if len(a)!=2 or 'maxcore' in seen:raise ValueError('Use %maxcore MiB per thread exactly once')
   d['maxcore']=int(a[1]);seen.add('maxcore')
  elif k.startswith('%'):
   block=k[1:]
   if block not in TYPES or len(a)!=1:raise ValueError('Unknown block '+k)
  elif k=='*':
   if geom is not None or len(a)<4:raise ValueError('Exactly one geometry required')
   q,m=int(a[2]),int(a[3]);kind=a[1].lower()
   if kind=='xyzfile' and len(a)==5:
    f=(p.parent/a[4]).resolve();geom=read_xyz(f);files[str(f)]=sha(f)
   elif kind=='xyz' and len(a)==4:
    rows=[]
    while i<len(lines) and lines[i].strip()!='*':
     v=shlex.split(lines[i],comments=True);i+=1
     if v:rows.append(v)
    if i==len(lines):raise ValueError('Missing geometry terminator')
    i+=1;geom=coords(rows)
   else:raise ValueError('Unknown coordinate specification')
  elif k=='endpoint' and len(a)==3 and a[1] in ('reactant','product'):
   raise ValueError('Use %search reactant/product for ADTSSEARCH; endpoint syntax is not consumed by this driver')
  else:raise ValueError('Unknown input: '+str(a))
 if block or not head or geom is None:raise ValueError('Incomplete input')
 if d['branch_integrator'] not in ('ab2','heun') or not math.isfinite(d['path_agreement_tol']) or d['path_agreement_tol']<=0:raise ValueError('Invalid branch integrator or agreement tolerance')
 if not math.isfinite(d['trust_radius']) or not 0<d['trust_radius']<=1.2 or not 0<=d['mode_directions']<=32:raise ValueError('Invalid molecular trust radius or curvature directions')
 method,ba,task=head
 if 'nprocs' in d:
  if 'threads' in seen:raise ValueError('Choose threads OR nprocs')
  d['threads']=d.pop('nprocs')
 if 'maxcore' in d:
  if 'memory_mib' in seen or d['maxcore']<=0:raise ValueError('Choose memory_mib OR positive maxcore')
  d['memory_mib']=d['maxcore']*d['threads']
 if shortcut:
  if seen.intersection(('model','solvent','dielectric')):raise ValueError('ADTS-SOLV(Water) conflicts with model/solvent/dielectric block settings')
  profile=dict(WATER)
  if shortcut!='adts-solv(water)':profile.update(surface_scheme='lebedev-gc2',surface_n=974 if shortcut.endswith('-tight)') else 590)
  for key,value in profile.items():
   if key not in seen:d[key]=value
  d['solvent_profile']=(WATER_PROFILE if shortcut=='adts-solv(water)' else 'water-gc2-2026.1-'+str(profile['surface_n']))+('-custom' if seen.intersection(set(WATER)|{'radii_file','nonpolar_file'}) else '')
 if d.get('model','adts').lower()!='adts':raise ValueError('Only ADTS solvent model; not SMD')
 if 'solvent' in d:
  if d['solvent'].lower()!='water' or 'dielectric' in seen:raise ValueError('Use water alias OR explicit dielectric')
  d['dielectric']=WATER['dielectric']
  d['solvent_profile']=WATER_PROFILE+('-custom' if seen.intersection(set(WATER)|{'radii_file'}) else '')
 search={k:d.pop(k) for k in TYPES['search'] if k in d}
 if task!='adtssearch' and search:raise ValueError('%search requires ADTSSEARCH')
 if task=='adtssearch':
  if not search.get('fixed_atom_order',False):raise ValueError('Explicit fixed_atom_order true required')
  names=search.get('structures',[])
  if 'reactant' in search or 'product' in search:
   if names or not ('reactant' in search and 'product' in search):raise ValueError('Provide reactant+product OR structures CSV')
   names=[search['reactant'],search['product']]
  if len(names)<2 or len({str((p.parent/f).resolve()) for f in names})!=len(names):raise ValueError('At least two distinct structure paths required')
  for k,default in [('mesh',13),('candidates',12)]:
   search.setdefault(k,default)
   if search[k]<(3 if k=='mesh' else 1):raise ValueError('Invalid search '+k)
  if search.get('max_pairs',1)<1:raise ValueError('Invalid max_pairs')
  search['relax']=search.get('relax',True);search['structure_paths']=[str((p.parent/f).resolve()) for f in names];search['memory_paths']=[str((p.parent/f).resolve()) for f in search.get('memory',[])]
  for f in search['structure_paths']+search['memory_paths']:
   e0,_=read_xyz(f)
   if e0!=geom[0]:raise ValueError('Atom order mismatch '+f)
   files[f]=sha(f)
 d['search']=search
 if method not in ('hf','pbe','pbe0','lda','mp2','lc-lda-pbec','cndo-g') or task not in ('sp','engrad','freq','opt','optts','optts-connect','connect','plan','adtssearch'):raise ValueError('Unsupported method or task')
 if 'basis_file' in d:
  f=(p.parent/d['basis_file']).resolve();ba=load_bse(f);files[str(f)]=sha(f);d['basis_provenance']=PROVENANCE[ba]
 if method=='cndo-g':
  if ba!='valence' or d['backend']!='semi' or d['dielectric'] is not None:raise ValueError('CNDO-G requires valence basis, semi backend, gas phase')
 elif ba not in BASES or d['backend'] not in ('packed','legacy'):raise ValueError('Unsupported basis/backend')
 if d['backend']=='legacy' and (ba.startswith('bse-') or any(el not in __import__('basis_data').BASES.get(ba,{}) for el in geom[0])):raise ValueError('External basis only in packed backend')
 if d['backend']=='packed' and method in ('mp2',):raise ValueError('MP2 remains available only in historical legacy drivers')
 if d['backend']=='legacy' and d['dielectric'] is not None and task in ('optts','optts-connect','connect','freq'):raise ValueError('Legacy continuum Hessian/TS not approved')
 if d['surface_scheme'] not in ('fibonacci','antipodal','lebedev','lebedev-gc2') or not math.isfinite(d['surface_width']) or d['surface_width']<=0 or not math.isfinite(d['surface_gamma']):raise ValueError('Invalid continuum parameters')
 if d['dispersion_s6'] is not None and method=='cndo-g':raise ValueError('No D2 parametrization for CNDO-G')
 if d['dielectric'] is not None and d['dielectric']<1:raise ValueError('Dielectric must be >=1')
 if d['dielectric'] is None and d['surface_gamma']!=0:raise ValueError('surface_gamma requires dielectric')
 if d['solver'] not in ('auto','dense','cg'):raise ValueError('Unknown solvent solver')
 for k in ['budget','maxiter','geom_maxiter','branch_maxiter','block','threads','surface_n','gtol','ctol','fd_step','hess_step','chol_tol','omega','branch_step','branch_displacement']:
  if not math.isfinite(d[k]) or d[k]<=0:raise ValueError('Nonpositive '+k)
 for k in ['ax','dispersion_s6','dielectric','memory_mib']:
  if d[k] is not None and not math.isfinite(d[k]):raise ValueError('Invalid '+k)
 if not 0<=d['ax']<=1 or (d['dispersion_s6'] is not None and d['dispersion_s6']<0) or (d['memory_mib'] is not None and d['memory_mib']<1):raise ValueError('Invalid parameters')
 if grid_profile is not None:
  if 'grid' in seen:raise ValueError('Choose grid profile OR explicit grid')
  d['grid']=list(grid_profile)
 if len(d['grid'])!=3 or min(d['grid'][:2])<4 or (d['grid'][2]<4 and d['grid'][2]!=1) or m<1:raise ValueError('Invalid grid or multiplicity')
 if d['grid'][2]==1:
  from scipy.integrate import lebedev_rule
  lebedev_rule(d['grid'][1])
 if stability_check and task not in ('sp','engrad'):raise ValueError('SCFStability is a single-geometry diagnostic')
 e,x=geom
 ne=sum(Z[a] for a in e)-q
 if ne<1 or m>ne+1 or (ne-(m-1))%2:raise ValueError('Electron count incompatible with charge/multiplicity')
 d['radii']=None;d['masses']=None
 for setting,key in [('radii_file','radii'),('masses_file','masses')]:
  if setting in d:
   f=(p.parent/d[setting]).resolve();v=json.loads(f.read_text());files[str(f)]=sha(f)
   if key=='radii':
    if not isinstance(v,dict) or any(a not in v or not math.isfinite(float(v[a])) or float(v[a])<=0 for a in e):raise ValueError('Positive radius in angstrom required for every element')
    d[key]={a:float(v[a]) for a in e}
   else:
    if not isinstance(v,list) or len(v)!=len(e) or any(not math.isfinite(float(t)) or float(t)<=0 for t in v):raise ValueError('Positive isotope mass in amu required for each atom')
    d[key]=[float(t) for t in v]
 if d['radii'] is not None and (d['backend']!='packed' or d['dielectric'] is None):raise ValueError('Custom radii require packed continuum')
 if any(v[0]!=e for v in refs.values()):raise ValueError('Endpoints must have exactly the same explicit atom mapping/order')
 d.update(method=method,basis=ba,task=task,charge=q,mult=m,elements=e,files=files,coordinate_units='angstrom input; bohr internal',geometry=x.tolist(),endpoints={k:v[1].tolist() for k,v in refs.items()})
 if d['dielectric'] is not None and d['surface_n']<24:raise ValueError('surface_n >= 24 required')
 d['nonpolar']=None
 if d['dielectric'] is not None and d['surface_scheme'] in ('lebedev','lebedev-gc2') and d['surface_n'] not in ORDERS:raise ValueError('Unsupported Lebedev grid size')
 if 'nonpolar_file' in d:
  if d['dielectric'] is None or d['backend']!='packed' or d['surface_gamma']!=0:raise ValueError('Nonpolar profile requires packed continuum without legacy gamma')
  f=(p.parent/d['nonpolar_file']).resolve();d['nonpolar']=validate_profile(json.loads(f.read_text()),e);files[str(f)]=sha(f)
 d['scf_mode']=scf_mode;d['grid_cache']=grid_cache
 d['stability_check']=stability_check
 d['solvation']=effective_profile(d)
 d['adjoint_mode']=d.pop('adjoint','reverse').lower();d['derivative_budget']=d.get('derivative_budget',0.)
 if d['adjoint_mode'] not in ('reverse','inner','auto') or not math.isfinite(d['derivative_budget']) or d['derivative_budget']<0:raise ValueError('Invalid ERI derivative controls')
 if d['derivative_budget'] and task not in ('engrad','plan'):raise ValueError('Derivative screening experimental: ENGRAD only, no approximate Hessian/TS/search')
 d['fixed_pivots']=None
 if 'pivots_file' in d:
  from pivots_r20 import validate
  f=(p.parent/d['pivots_file']).resolve();d['fixed_pivots']=validate(json.loads(f.read_text()),e,ba);files[str(f)]=sha(f)
 return d
