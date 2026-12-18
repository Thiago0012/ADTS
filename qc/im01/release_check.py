from evidence import *
p=raw/'controls/final'
r=read(p/'NH3/result.json');s=read(p/'network/result.json');b=read(raw/'controls/one_shot_final/result.json')
assert s['network']==b['network'] and s['connected'] and s['accounting']['native_new_evaluations']==0
assert r['connected'] and r['optimization']['refreshes']
t=read(p/'freq/result.json');i=read(p/'irc/result.json')
assert t['local'] and i['connected']
for z in (t,i):assert z['accounting']['native_new_evaluations']==0
h=read(raw/'controls/integrated/result.json')
d=compare(r,h)
assert r['protocol']!=h['protocol']
a=compare(r,t);c=compare(r,i)
validate('NH3_release',p/'NH3/checkpoint',r)
validate('NH3_release_irc',p/'irc/checkpoint',i)
for j,kind in enumerate(('trans','cis')):
    q=read(p/f'network/seed_{j:02d}/result.json')
    validate(kind,p/'network/checkpoint',q)
    prior=read(raw/f'controls/one_shot_final/seed_{j:02d}/result.json')
    assert q['irc']==prior['irc']
save_json(out/'IM01_RELEASE_CHECK.json',dict(NH3_vs_base=d,NH3_freq=a,NH3_irc=c,network_identical=True,
   defaults_new=r['accounting']['native_new_evaluations'],ts_Eh=r['certificate']['E'],protocol=r['protocol']))
print('PASS_SELECTED',d['max_dcm'],s['status'])
