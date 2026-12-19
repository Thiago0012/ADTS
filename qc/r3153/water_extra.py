"""Secondary SC01 perturbations, ordered before inspecting any aqueous perturbation outcomes."""
from jobs3153 import *
assert (raw/'G5_long_ADV/timing.json').exists()
reserved={'SiOH4':104,'SN2':108,'SiOH4W':10}
allow=3500-sum(read(p)['Egs'] for p in raw.glob('*/timing.json') if not p.parent.name.startswith('G2w_'))
allow-=sum(v for k,v in reserved.items() if not (raw/('G3_'+k+'_ADV/timing.json')).exists())
cap=64 if allow>=256 or allow<224 else 56
cases=[('water',.12),('cisW',-.12)]
print('initial allowance',allow,'pair cap',cap,flush=True)
for case,d in cases[:max(0,allow//(2*cap))]:
    tag='G2w_'+case
    pair(case,tag,d,'mix',cap)
    event(tag,'SC01 suplementar ±0.12 mix · '+case+' · '+str([read(raw/(tag+'_'+arm)/'timing.json')['status'] for arm in ['Q02','ADV']]))
