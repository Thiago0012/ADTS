"""Portable independent screening of endpoints and user-supplied geometry memory."""
from discovery_r6 import read_xyz,align,xyz
from portfolio_r6 import screen
import argparse,hashlib
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument('reactant');p.add_argument('product');p.add_argument('--charge',type=int,required=True);p.add_argument('--multiplicity',type=int,required=True);p.add_argument('--out',required=True);p.add_argument('--candidates',nargs='*',default=[]);p.add_argument('--memory',nargs='*',default=[]);p.add_argument('--accept-fixed-atom-order',action='store_true');p.add_argument('--orca-export',action='store_true',help='Export optional input templates ONLY for Si/O/H silicate protocol');a=p.parse_args()
el,x=read_xyz(a.reactant);ep,y=read_xyz(a.product)
if not a.accept_fixed_atom_order or el!=ep:raise ValueError('Explicit fixed atom mapping required')
if len(el)<2 or not np.isfinite(x).all() or not np.isfinite(y).all():raise ValueError('Invalid geometry')
y=align(x,y)
if np.linalg.norm(y-x)<1e-6:raise ValueError('Identical endpoints')
out=Path(a.out)
if out.exists() and any(out.iterdir()):raise ValueError('Use new output directory')
props=[(f'linear{i:02}','endpoint',(1-t)*x+t*y,{'source':'generated from endpoints','t':float(t)}) for i,t in enumerate(np.linspace(.1,.9,9),1)]
for kind,files in [('supplied',a.candidates),('user_memory',a.memory)]:
 for i,f in enumerate(files):
  e,z=read_xyz(f)
  if e!=el:raise ValueError('Atom order mismatch '+str(f))
  props.append((f'{i+1:03}_{Path(f).stem}',kind,z,{'file':str(f),'sha256':hashlib.sha256(Path(f).read_bytes()).hexdigest()}))
r=screen(el,x,y,props,a.charge,a.multiplicity,out,orca_export=a.orca_export)
print(f'{len(r["all"])} screened; {len(r["selected"])} selected; all exploratory')
