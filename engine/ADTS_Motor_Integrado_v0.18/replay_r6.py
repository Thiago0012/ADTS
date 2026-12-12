"""Portable replay of the portfolio from bundled source geometries."""
import json,hashlib
from pathlib import Path
import numpy as np
from discovery_r6 import read_xyz
from portfolio_r6 import screen
D=Path(__file__).resolve().parent
rows={r['name']:r for r in json.loads((D/'inputs.json').read_text()) if not r['name'].endswith('_T')}
for folder in sorted((D/'portfolio_sources').iterdir()):
 if not folder.is_dir():continue
 key=folder.name;r,p=rows[key+'_R'],rows[key+'_P'];props=[]
 for f in sorted(folder.glob('*.xyz')):
  kind,name=f.stem.split('_',1)
  if kind=='irc':kind='irc_memory';name=name.removeprefix('memory_')
  elif kind=='archived':kind='archived_alt';name=name.removeprefix('alt_')
  el,z=read_xyz(f);assert el==r['el'];props.append((name,kind,z,dict(file=str(f.relative_to(D)),sha256=hashlib.sha256(f.read_bytes()).hexdigest())))
 a=screen(r['el'],np.array(r['x']),np.array(p['x']),props,-1,1,D/'replay'/key);print(key,len(a['all']),len(a['selected']),flush=True)
