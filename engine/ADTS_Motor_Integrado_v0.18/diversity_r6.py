"""Post-hoc exploratory alternative to energy-only screening. Equal 3-seed budget.
Selection from endpoint pool only; references consulted only in separate audit after freeze.
"""
from discovery_r6 import xyz
from portfolio_r6 import rms
from pathlib import Path
import json,numpy as np,shutil
D=Path(__file__).parent;out=D/'diversity';out.mkdir(exist_ok=True);frozen={}
for p in sorted((D/'portfolio').glob('*/portfolio.json')):
 k=p.parent.name;d=json.loads(p.read_text());pool=[r for r in d['all'] if r['kind']=='endpoint' and 'E'in r];pick=[next(r for r in pool if r['name']=='05_linear')]
 while len(pick)<3:
  r=max((r for r in pool if r['name'] not in {s['name'] for s in pick}),key=lambda r:min(rms(np.array(r['x']),np.array(s['x'])) for s in pick));pick.append(r)
 frozen[k]=[r['name'] for r in pick];folder=out/k;folder.mkdir(exist_ok=True)
 # XYZ labels are from the endpoint source, no reference TS involved.
 el=[a.split()[0] for a in (D/'portfolio_sources'/k/'endpoint_05_linear.xyz').read_text().splitlines()[2:]]
 for i,r in enumerate(pick):xyz(folder/f'{i+1:02}_{r["name"]}.xyz',el,np.array(r['x']),'endpoint diversity proposal; not confirmed TS')
(out/'frozen.json').write_text(json.dumps(frozen,indent=2))
refs={r['name']:r for r in json.loads((D/'inputs.json').read_text())};res={}
for k,pick in frozen.items():
 d=json.loads((D/'portfolio'/k/'portfolio.json').read_text());ref=np.array(refs[k+'_T']['x']);rr={r['name']:r for r in d['all'] if r['kind']=='endpoint'};rank=[r['name'] for r in d['selected'] if r['kind']=='endpoint'];dist=lambda names:[rms(ref,np.array(rr[n]['x'])) for n in names];res[k]=dict(diversity=pick,diversity_rmsd_A=dist(pick),ranked=rank,ranked_rmsd_A=dist(rank))
(out/'audit.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
