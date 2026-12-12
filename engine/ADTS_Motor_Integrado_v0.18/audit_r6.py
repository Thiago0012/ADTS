"""Retrospective evaluation only; run after freezing screening outputs."""
import json,numpy as np
from pathlib import Path
from portfolio_r6 import rms
D=Path(__file__).parent;r={r['name']:r for r in json.loads((D/'inputs.json').read_text())};res={}
for f in sorted((D/'portfolio').glob('*/portfolio.json')):
 d=json.loads(f.read_text());k=f.parent.name;t=np.array(r[k+'_T']['x']);rmsd=lambda p:rms(t,np.array(p['x']));s=d['selected'];a=d['all'];res[k]={'all_count':len(a),'selected_count':len(s),'midpoint_rmsd_A':rmsd(next(x for x in a if x['name']=='05_linear')),'endpoint_best_all_rmsd_A':min(rmsd(x) for x in a if x['kind']=='endpoint'),'endpoint_best_selected_rmsd_A':min(rmsd(x) for x in s if x['kind']=='endpoint'),'selected':[{'name':x['name'],'kind':x['kind'],'reasons':x['reasons'],'rmsd_A':rmsd(x),'perp_gradient':x['perp_gradient'],'delta_R':x['delta_R']} for x in s]}
(D/'portfolio_audit.json').write_text(json.dumps(res,indent=2))
