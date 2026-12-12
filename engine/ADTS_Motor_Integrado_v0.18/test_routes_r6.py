import json,sys,time
from pathlib import Path
import numpy as np
from discovery_r6 import search,xyz
D=Path(__file__).parent;rows={r['name']:r for r in json.load(open(D/'inputs.json')) if r['name'][-1]!='T'};seeds={r['name']:r for r in json.load(open(D/'endpoint_seeds.json'))}
for key in sys.argv[1:] or ['C_TS1','C_TS2','P14_TS1','P14_TS2']:
 r,p=rows[key+'_R'],rows[key+'_P'];assert r['el']==p['el'];seed=seeds[key+'_seed'];o=search(r['el'],np.array(r['x']),np.array(p['x']),-1,1,D/'search'/key,images=5,maxiter=35,budget=1600,memory=[('previous_endpoint_only_seed',np.array(seed['x']))],maxref=6);print(key,o['calls'],[(c['name'],c.get('refiner',{}).get('status'),c.get('full_gradient'),c.get('error')) for c in o['candidates']],flush=True)
