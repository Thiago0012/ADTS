"""Compare archived, resumed and independently recertified molecular results."""
from evidence import *
def pair(left,right):
    a,b=[read(f/'result.json') for f in [left,right]]
    assert a['connected'] and b['connected'] and a['protocol']==b['protocol']
    c,e=a['certificate'],b['certificate']
    x,y=np.array(c['geometry_bohr']),np.array(e['geometry_bohr'])
    m=np.array(c['masses_u'])
    d,R=align(x,y,m)
    mode=np.array(c['unstable_mode'])@R;u=np.array(e['unstable_mode'])
    t=np.sum(m[:,None]*u*mode)
    de=abs(c['E']-e['E']);df=np.max(abs(np.subtract(c['frequencies_cm1'],e['frequencies_cm1'])))
    assert abs(t)>=.99 and d<.002 and de<=1e-6 and df<1.
    l,r=a['irc']['branches'],b['irc']['branches']
    if t<0:r=r[2:]+r[:2]
    rows=[]
    for one,two in zip(l,r,strict=True):
        p,q=one['endpoint'],two['endpoint']
        dx=distance(p['geometry_bohr'],q['geometry_bohr'],m)
        du=abs(p['E']-q['E'])
        dp=polyline_distance([(np.array(f['q']).reshape(-1,3)@R).ravel() for f in one['path']],[f['q'] for f in two['path']])
        rows.append(dict(sign=one['sign'],level=one['level'],dx=dx,dE=du,path=dp,
            barrier_delta_kcal=abs((c['E']-p['E'])-(e['E']-q['E']))*627.509474))
    ok=all(row['dx']<=.002 and row['dE']<=1.e-6 and row['path']<=.005 for row in rows)
    return dict(ts_distance=d,dE=de,max_dcm=df,overlap=abs(t),pairs=rows,agreement=ok)
if __name__=='__main__':
    reports={}
    for name in ['audit/precision_network','controls/one_shot_final']:
        r=read(raw/name/'result.json');n=r['network']
        assert len(n['saddles'])==2 and len(n['edges'])==2 and len(n['nodes'])==2
        assert not r['conflicts'] and not n['identity_ambiguities']
        assert all(sorted(u['ends'])==[0,1] for u in n['edges'])
        assert all(j['connected'] for j in r['jobs'])
        p=raw/name/'checkpoint'
        assert max(read(f)['electronic']['residual'] for f in p.glob('*.json') if not f.name.endswith('.scf.json'))<1.e-11
    for j,key in enumerate(['trans','cis']):
        seed=f'seed_{j:02d}'
        reports[key]=pair(raw/'audit/precision_network'/seed,raw/'controls/one_shot_final'/seed)
        assert reports[key]['agreement']
    if (raw/'audit/SiH2O_bdf/result.json').exists() and read(raw/'audit/SiH2O_bdf/result.json')['connected']:
        reports['SiH2O']=pair(raw/'audit/SiH2O_resume',raw/'audit/SiH2O_bdf')
    for k,r in reports.items():
        print(k,r['agreement'],r['max_dcm'],r['dE'],max(u['path'] for u in r['pairs']))
    save_json(out/'IM01_PAIRS.json',reports)
