from evidence import *
from crosscheck import pair
ext=raw/'audit/extended'
confirmed=read(ext/'network/result.json')
again=read(ext/'replay/result.json')
assert again['network']==confirmed['network'] and not again['accounting']['native_new_evaluations']
assert len(again['network']['saddles'])==len(again['network']['nodes'])==len(again['network']['edges'])==2
assert all(sorted(u['ends'])==[0,1] for u in again['network']['edges'])
assert not again['network']['identity_ambiguities'] and not again['conflicts']
rows=[]
for name in ('NH3','irc','network/seed_00','network/seed_01'):
    r=read(ext/name/'result.json')
    assert r['connected'] and r['audit']['supported']
    for a in r['audit']['additional_probes']:
        assert a['sampled']==a['dimension']==5 and not a['warning']
        rows.append(dict(job=name,sign=a['sign'],arc=a['arc'],dim=a['dimension'],ritz=a['ritz_min'],second=a['second']))
table('IM01_MONITORS.csv',rows)
assert not read(ext/'irc/result.json')['accounting']['native_new_evaluations']
for j in ('seed_00','seed_01'):
    old=read(raw/'controls/one_shot_final'/j/'result.json')
    new=read(ext/'network'/j/'result.json')
    assert old['irc']==new['irc']
    assert old['certificate']==new['certificate']
gates=dict(NH3=compare(read(ext/'NH3/result.json'),read(ext/'irc/result.json')),
           H2O2=confirmed['jobs'],connections=confirmed['network']['edges'],
           replay_Eg=again['accounting']['native_new_evaluations'],decision='PASS_SELECTED',
           general_standard=False,SiOAl_connectivity=False,SiOSi_connectivity=False)
rows=[]
for name in ['SiH2O_bdf','SiH2O_resume']:
    d=read(raw/'transfer'/(name+'_review')/'data.json')
    assert d['status']=='transverse_review' and not d['result']['connected'] and not d['result']['irc']['edges']
    p=raw/'transfer'/(name+'_spectrum')
    a=read(p/'data.json')
    assert a['status']=='transverse_review' and len(a['probes'])==10
    for z in a['probes']:
        u,v=z['stencils']
        assert len(u['w'])==5 and len(v['w'])==5
        rows.append(dict(source=name,level=z['level'],arc=z['arc'],sign=z['sign'],lambda_h=u['w'][0],lambda_fine=v['w'][0],
                         delta_norm=z['delta'],asym_h=u['asym'],asym_fine=v['asym'],warning=z['alert']))
    gates[name]=dict(decision='transverse_review',alerts=sum(int(z['alert']) for z in a['probes']))
table('IM01_TRANSVERSE.csv',rows)
s=read(out/'IM01_SiOH4.json')
gates['SiOH4']=dict(connected=False,position=s['SiOH4_center']['status'],pilot=s.get('pilot',{}).get('status'))
for label in ('pilot','scaled'):
    if label in s:
        gates['SiOH4'][label]=dict(status=s[label]['status'],accepted_steps=[b['steps'] for b in s[label]['branches']])
for tag in ('AlOH_bdf','HCN_bdf'):
    r=read(raw/'audit'/tag/'result.json')
    assert r['connected'] and all(a.get('sampled')==a.get('dimension') for t in r['irc']['branches'] for a in t['warnings'])
    gates[tag]=r['status']
if (ext/'HCN/result.json').exists():
    gates['HCN_release']=read(ext/'HCN/result.json')['status']
save_json(out/'IM01_GATES.json',gates)
print('PASS_SELECTED')
