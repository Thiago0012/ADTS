from base import *
from collections import Counter
from scipy.stats import binomtest
sys.path.insert(0,str(root/'qc/im01'))
from evidence import check,align
from freq_r314 import spectrum_ok
def summarize(label,groups):
    rows=[]
    for arm,data in groups.items():
        base=groups['full']
        assert data.keys()==base.keys()
        succ=sum(d['success'] for d in data.values())
        cost=sum(d['calls'] for d in data.values())
        lo,hi=binomtest(succ,len(data)).proportion_ci(method='wilson')
        a=sum(d['success'] and not base[k]['success'] for k,d in data.items())
        b=sum(not d['success'] and base[k]['success'] for k,d in data.items())
        common=[k for k in data if data[k]['success'] and base[k]['success']]
        rows.append(dict(sample=label,arm=arm,N=len(data),success=succ,Wilson_low=lo,Wilson_high=hi,
            false=sum(d['false'] for d in data.values()),calls=cost,per_success=cost/succ if succ else None,
            seconds=sum(d['seconds'] for d in data.values()) if not any(d.get('imported') for d in data.values()) else None,wins_against_MR=a,losses_against_MR=b,
            common_N=len(common),common_calls=sum(data[k]['calls'] for k in common),
            paired_MR_calls=sum(base[k]['calls'] for k in common),
            censored=sum('budget' in d['status'].lower() for d in data.values())))
    return rows
def grouping(rows):
    return {a:{r['case']:r for r in rows if r['arm']==a} for a in dict.fromkeys(i['arm'] for i in rows)}
def analytic():
    stats=[];actions=[]
    for sample in ('training','reserved','stress'):
        a=read(raw/(sample+'.json'))
        stats.extend(summarize(sample,grouping(a)))
        for i in a:
            if i['arm']!='full':continue
            t=i['log'];count=Counter(j['action'] for j in t)
            trials=[j for j in t if j['action']=='trial']
            actions.append(dict(sample=sample,case=i['case'],status=i['status'],target=i['success'],
                 rejected=sum(not b['accepted'] for b in trials),corrections=count['normal'],
                 improved=sum(j['error_after']<j['error_before'] for j in t if j['action']=='normal'),
                 probes=count['probe'],escape=count['escape'],cost=i['calls'],
                 max_grad_error=max([j['error'] for j in trials],default=0),
                 max_energy_error=max([abs(j['energy_error']) for j in trials],default=0)))
    table('analytical_summary.csv',stats);table('diagnostics.csv',actions)
def molecule(p):
    a=read(p/'metrics.json');r=read(p/'result.json')
    acc=r['accounting'];case=a['case'];c=r.get('certificate')
    assert a['code'] in (0,2) and a['calls']==a['attempts']<=100
    a['timing']='restart_only' if a.get('imported') else 'complete'
    if a.get('imported'):
        cache0=raw/'interruption'/p.name/'checkpoint'
        old={q.stem for q in cache0.glob('*.json') if not q.name.endswith('.scf.json')}
        assert old==set(read(p/'reused.json')['keys'])
        for k in old:assert (cache0/(k+'.json')).read_bytes()==(p/'checkpoint'/(k+'.json')).read_bytes()
    assert a['pid']==r['protocol'] and acc['budget']==100
    assert (p/'input.inp').read_bytes()==(here/'inputs'/case/'job.inp').read_bytes()
    cache=p/'checkpoint';residuals=[]
    for f in cache.glob('*.json'):
        if f.name.endswith('.scf.json'):continue
        z=read(f);e=z['electronic']
        key=hashlib.sha256(a['pid'].encode()+np.asarray(z['x'],dtype='<f8').tobytes()).hexdigest()
        assert z['protocol']==a['pid'] and key==z['key']==f.stem
        assert np.isfinite(z['g']).all() and np.isfinite(z['E']) and min(e['scf_control']['orbital_gaps_Eh'])>0
        residuals.append(e['residual'])
    assert len(residuals)==acc['unique_successful_Eg']
    sc02=case in ('cis','trans')
    assert max(residuals)<(1.e-11 if sc02 else 1.e-8)
    if sc02:assert read(p/'water.json')['profile']['model']=='ADTS-SOLV-Water-SC02-G'
    a.update(local=r['local'],success=False,arm={'MR':'full','ADV':'3153'}.get(a['arm'],a['arm']),
             false=False,sc02=sc02,max_residual=max(residuals))
    if r['local']:
        check(cache,c,1,a['pid'])
        b=read(here/'inputs'/case/'ref.json')
        x,y,m=map(np.asarray,(c['geometry_bohr'],b['geometry_bohr'],c['masses_u']))
        d,R=align(x,y,m)
        overlap=abs(np.sum(m[:,None]*(np.asarray(c['unstable_mode'])@R)*b['unstable_mode']))
        df=max(abs(np.asarray(c['frequencies_cm1'])-b['frequencies_cm1']))
        de=abs(c['E']-b['E'])
        a.update(MW=d,overlap=overlap,dE_Eh=de,E_Eh=c['E'],max_delta_cm1=df,imag_cm1=c['frequencies_cm1'][0],
            grad=c['gradient_norm'],success=bool(d<=.002 and de<=1.e-6 and overlap>=.99),samples=len(c['samples']))
    return a
def audit():
    rows=[molecule(p.parent) for p in sorted(raw.glob('*/metrics.json'))]
    table('molecular.csv',rows)
    summary=[]
    for env,iswater in [('SC02',True),('gas',False)]:
        subset=[a for a in rows if a['sc02']==iswater]
        if len(subset)!=8:continue
        for name in set(a['case'] for a in subset):
            assert len({r['pid'] for r in subset if r['case']==name})==1
        summary.extend(summarize(env,grouping(subset)))
    if summary:table('molecular_summary.csv',summary)
    print('molecular',len(rows),'calls',sum(r['calls'] for r in rows),'target',sum(r['success'] for r in rows))
    for a in rows:print(a['case'],a['arm'],a['status'],a['success'],a['calls'])
    t=[read(p)['row'] for p in sorted(raw.glob('*/trial.json'))]
    if t:table('transfer.csv',t)
    if '--final' in sys.argv:
        assert len(rows)==16 and len(t)==3
        count=sum(r['calls'] for r in rows)+sum(r['fresh'] for r in t)
        assert count<=1800
        print('new E/g',count)
if __name__=='__main__':analytic();audit()
