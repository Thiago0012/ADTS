"""Independent evidence reconstruction, no E/g. Reuses IM01 identity & checkpoint validators."""
from jobs3153 import *
from collections import Counter,defaultdict
import csv
sys.path.insert(0,str(root/'qc/im01'))
from evidence import check,validate,align,record
from generation import target,ids
from scipy.stats import binomtest

def table(name,rows):
    with (out/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        w.writeheader();w.writerows(rows)
def lines(name,rows):
    with (out/name).open('w') as f:
        for row in rows:f.write(json.dumps(jsonable(row),allow_nan=False,separators=(',',':'))+'\n')
def compare(c,b):
    m=np.asarray(c['masses_u'])
    d,R=align(np.asarray(c['geometry_bohr']),np.asarray(b['geometry_bohr']),m)
    overlap=abs(np.sum(m[:,None]*(np.array(c['unstable_mode'])@R)*b['unstable_mode']))
    de=abs(c['E']-b['E'])
    df=max(abs(np.asarray(c['frequencies_cm1'])-b['frequencies_cm1']))
    return dict(MW=d,dE_Eh=de,overlap=overlap,max_df_cm1=df,match=bool(d<=.002 and de<=1e-6 and overlap>=.99))

def prior(tag):
    if tag in ('G3_AlOH','G3_SiOH4','G3_SiH2O'):return read(here/'reference_data'/(tag[3:]+'.json'))['certificate']
    if tag.startswith('G2'):return reference(read(inputs/tag/'source.json')['case'])['certificate']
    if tag.startswith('G3_sc02'):return read(root/('qc/r315/results/SC02_'+tag.split('_')[-1]+'_590.json'))['certificate']
    if tag.startswith(('G4_','G5_')):return reference({'NH3':'NH3','goal':'HCN','short':'trans','long':'cis','cartesian':'trans'}[tag.split('_')[1]])['certificate']

def stats(rows):
    groups=defaultdict(dict)
    for a in rows:groups[a['set'],a['arm']][a['case']]=a
    result={}
    for (sample,arm),data in groups.items():
        n=len(data);s=sum(i['success'] for i in data.values());calls=sum(i['calls'] for i in data.values())
        ci=binomtest(s,n).proportion_ci(method='wilson')
        ref=groups[sample,'Q02'];assert set(ref)==set(data)
        wins=sum(i['success'] and not ref[k]['success'] for k,i in data.items())
        losses=sum(not i['success'] and ref[k]['success'] for k,i in data.items())
        result.setdefault(sample,{})[arm]=dict(N=n,success=s,Wilson95=[ci.low,ci.high],calls=calls,
            cost_success=calls/s if s else None,win=wins,loss=losses,censored=sum(i['censored'] for i in data.values()),
            unique=len({i['cluster'] for i in data.values() if i.get('cluster')}))
    return result

def main_audit():
    jobs=[];cost=[];ab=[];rec=[];cand=[];irc=[];profile=[]
    for sample in ['train','holdout','transfer021']:
        clusters=defaultdict(list)
        for a in read(raw/(sample+'.json')):
            case=a.get('tag') or a['name']+'_'+str(a['seed'])
            key=''
            if a['success']:
                if 'y' in a:
                    points=clusters[a['name'],a['k']]
                    y=np.array(a['y'])
                    if not any(norm(y-z)<=.002 for z in points):points.append(y)
                    key=str((a['name'],a['k'],next(i for i,z in enumerate(points) if norm(y-z)<=.002)))
                else:key=case
            ab.append(dict(set=sample,arm=a['variant'],case=case,status=a['status'],success=a['success'],
                cluster=key,calls=a['calls'],false=a.get('false'),censored='budget' in a['status']))
    for f in sorted(raw.glob('*/timing.json')):
        t=read(f);p=f.parent;r=read(p/'result.json');name=p.name;tag=t['tag']
        a=r['accounting'];c=r.get('certificate');cache=p/'checkpoint';pid=r['protocol']
        assert t['rc'] in (0,2) and a['attempted_new_Eg']<=t['cap']
        files=[x for x in cache.glob('*.json') if not x.name.endswith('.scf.json')]
        assert len(files)==a['unique_successful_Eg']
        resid=[]
        for file in files:
            d=read(file)
            assert file.stem==hashlib.sha256(pid.encode()+np.asarray(d['x'],dtype='<f8').tobytes()).hexdigest()
            assert d['protocol']==pid and d['key']==file.stem and np.isfinite(d['E']) and np.isfinite(d['g']).all()
            resid.append(d['electronic']['residual'])
        reuse=len(read(p/'reused.json')['keys']) if (p/'reused.json').exists() else 0
        classification=r.get('classification','LOCAL_INDEX1' if r['local'] else ('BUDGET_EXHAUSTED' if 'budget' in r['status'].lower() else 'INCONCLUSIVE'))
        j=dict(job=name,**t,classification=classification,local=r['local'],connected=r['connected'],protocol=pid,
               logical=a['attempted_new_Eg'],reuse=reuse,max_scf_residual=max(resid,default=None))
        if r['local']:
            n=check(cache,c,1,pid)
            j.update(E_Eh=c['E'],grad_Eh_bohr=c['gradient_norm'],imag_cm1=c['frequencies_cm1'][0],modes=n)
            b=prior(tag)
            if b:j.update(compare(c,b))
        if r['connected']:
            key='NH3' if 'NH3' in tag else 'cis'
            summary,steps=validate(key,cache,r)
            irc.append(summary);profile.extend(steps)
            old=reference('NH3' if key=='NH3' else 'trans')
            x,y=[np.asarray(old['audit']['endpoints'][i]['verified']) for i in (1,3)]
            m=read(inputs/tag/'spec.json');mass=np.array(c['masses_u'])
            def trial(z,goals):
                return target(dict(m,product=dict(zip(ids(m),z)),goals=goals),x,r,mass)
            g=dict(pair=['1','2'],r_bohr=norm(y[0]-y[1]),weight=1.)
            checks=dict(mapped=trial(y,[]),correct=trial(y,[g]),same_side=trial(x,[]),wrong_goal=trial(y,[dict(g,r_bohr=8.)]))
            assert not checks['wrong_goal']['match'] and not checks['same_side']['match']
            save_json(out/(tag+'_targets.json'),checks)
            j.update(posthoc=checks['mapped']['match'])
        jobs.append(j)
        if tag.startswith('G2'):
            part=tag.split('_')[0]
            ab.append(dict(set=part,arm=t['arm'],case=tag,status=r['status'],success=j.get('match',False),
                    cluster=read(inputs/tag/'source.json')['case'] if j.get('match') else '',calls=j['logical'],
                    censored='budget' in r['status'].lower()))
        hist=r.get('recovery',[]);counts=Counter(b['action'] for b in hist)
        for i,b in enumerate(hist):rec.append(dict(job=name,event=i,**b))
        for i,b in enumerate(r.get('candidates',[])):cand.append(dict(job=name,candidate=i,**b))
        epochs=[v for z in r.get('optimization',{}).get('attempts',[]) for v in z['result'].get('epochs',[])]
        for v in epochs:
            for k in ('models','recoveries','escapes','history'):
                for item in (v[k] if isinstance(v.get(k),list) else [v.get(k)]):rec.append(dict(job=name,action=k,data=item))
        cost.append(dict(job=name,physical=t['Egs'],logical=j['logical'],requests=a['requests'],imported=reuse,
                successful=len(files),refused=a['geometry_refusals'],center_samples=len((c or {}).get('samples',[])),
                advanced_selective_stencils=4*counts['selective_hvp'],advanced_central_stencils=2*(counts['central_model']+counts['refine_asymmetry'])*(c or {}).get('dimension',0) if c else None,
                probe=counts['limited_probe'],baseline_model_Eg=sum(h.get('new_calls',0) for v in epochs for h in v['models']),
                rejected=sum(b['action']=='trial' and not b['accepted'] for b in hist)+sum(v['rejected_steps'] for v in epochs),
                seconds=t['seconds'],process_peak_KiB=t['peak']))
    for f in sorted(raw.glob('G3_plan*/proposals.json')):
        for a in read(f):cand.append(dict(job=f.parent.name,**a))
    for j in jobs:
        if j['tag'].startswith('G2'):
            assert len({k['protocol'] for k in jobs if k['tag']==j['tag']})==1
    table('RESULTS.csv',jobs);table('COST.csv',cost);table('ABLATION.csv',[a for a in ab if a['set']!='G2w'])
    if any(a['set']=='G2w' for a in ab):table('WATER_EXTRA.csv',[a for a in ab if a['set']=='G2w'])
    lines('RECOVERY.jsonl',rec);lines('CANDIDATES.jsonl',cand)
    if irc:table('IRC.csv',irc);table('PROFILE.csv',profile)
    s=stats(ab);save_json(out/'PAIRED.json',{k:v for k,v in s.items() if k!='G2w'})
    if 'G2w' in s:save_json(out/'WATER_EXTRA.json',s['G2w'])
    used=sum(j['Egs'] for j in jobs);sol=sum(j['Egs'] for j in jobs if 'sc02' in j['job'])
    assert used<=3500 and sol<=100
    print('jobs',len(jobs),'physical',used,'SC02',sol,'local',sum(j['local'] for j in jobs),'connected',len(irc))
    for part in ('G2','G2p','G2s'):
        print(part,[(v['success'],v['calls']) for v in s[part].values()])
    print('identity exceptions',[j['job'] for j in jobs if j.get('match')==False])
if __name__=='__main__':main_audit()
