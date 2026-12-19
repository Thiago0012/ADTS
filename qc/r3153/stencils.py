"""Nominal stencil work by stage. Actual unique calls and imports are in COST.csv."""
from audit import *
from freq_r314 import chart
result=[]
for f in sorted(raw.glob('*/timing.json')):
    t=read(f);p=f.parent;r=read(p/'result.json')
    d=native.driver.parse(p/'effective.inp')
    ch=chart(np.array(d['geometry']),d['masses'] or [native.driver.MASS[e] for e in d['elements']])
    n=ch.Q.shape[1];rec=r.get('recovery',[])
    counts=Counter(k['action'] for k in rec)
    branches=r.get('irc',{}).get('branches',[])
    epochs=[v for z in r.get('optimization',{}).get('attempts',[]) for v in z['result'].get('epochs',[])]
    result.append(dict(job=p.name,dimension_initial=n,central_ADV_2n=2*n*(counts['central_model']+counts['refine_asymmetry']),
        generation_low_mode_2n=2*n*int(any(j['origin']=='low_mode' for j in r.get('candidates',[]))),
        transverse_children=counts['transverse_child'],minimum_children=counts['minimum_child'],
        selective_ADV_4=sum(4 for k in rec if k['action']=='selective_hvp'),
        partial_probe_calls=sum(k['diagnostic']['new_calls'] for k in rec if k['action']=='limited_probe'),
        rejected_domain=counts['domain_child']+counts['scf_domain_backoff'],
        chart_boundary=sum(k.get('why')=='chart reach' for k in rec),
        Q02_model_calls=sum(z.get('new_calls',0) for v in epochs for z in v['models']),
        TS_samples=len((r.get('certificate') or {}).get('samples',[])),
        endpoint_samples=sum(len((b.get('endpoint') or {}).get('samples',[])) for b in branches),
        path_points=sum(len(b.get('path',[])) for b in branches)))
table('STENCILS.csv',result)
