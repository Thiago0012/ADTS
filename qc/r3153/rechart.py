"""Single exploratory follow-up after a confirmed chart-boundary failure."""
from jobs3153 import *
tag='G3_SN2_rechart'
prev=raw/'G3_SN2_ADV'
r=read(prev/'result.json')
assert r['status']=='inconclusive' and r['accounting']['attempted_new_Eg']==53
assert sum(i.get('why')=='chart reach' for i in r['recovery'])>=2
assert (raw/'G3_SN2_ADV.replay').exists()
d=inputs/tag;d.mkdir(exist_ok=True)
spec=read(inputs/'G3_SN2/spec.json')
spec.update(budget=175,variant='rechart')
save_json(d/'spec.json',spec)
(d/'job.inp').write_text((inputs/'G3_SN2/job.inp').read_text().replace('budget 108','budget 175'))
job(tag,'ADV',['--resume-from',str(prev)])
t=read(raw/(tag+'_ADV')/'result.json')
assert t['recovery'][:len(r['recovery'])]==r['recovery']
assert t['accounting']['native_new_evaluations']<=122
event('rechart','SN2, intervenção pós-hoc, teto ampliado e prefixo idêntico. '+t['classification']+' '+str(t['accounting']))
