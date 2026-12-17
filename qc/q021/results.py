"""Compile only completed artifacts. No optimization, interpolation or fresh E/g."""
from laboratory import *
import csv

rows=[];audit={}
def add(name,scope,**fields):
    rows.append(dict(scope=scope,job=name,**fields))
def cert_fields(c):
    if not c:return {}
    result=dict(certificate=c.get('status'),index=c.get('index'),gR=c.get('gradient_norm'),
                E_Eh=c.get('E'),indicator=c.get('error_indicator'),unresolved=c.get('unresolved'))
    if spectrum_ok(c):result.update(cm1_first=c['frequencies_cm1'][0],modes=len(c['frequencies_cm1']))
    return result

def references():
    for tag in ('Cl','ClT'):
        p=raw/f'G2/{tag}.adts'
        oldpart=raw/('G2/interruptionT' if tag=='ClT' else 'G2/interruption')
        sm=read(p/f'{tag}.summary.json');r=read(p/f'{tag}.results/r314/result.json')
        a=sm['r314_accounting'];pid=sm['protocol'];c=r.get('certificate')
        keys=[]
        with open(p/f'{tag}.energies.csv') as f:
            for t in csv.reader(f):
                if t[1]=='GRADIENT_COMPLETE':keys.append(t[0])
        keys=list(dict.fromkeys(keys))
        assert len(keys)==a['unique_successful_Eg']
        data=[]
        for k in keys:
            rec=read(p/f'.adts_work/{tag}/checkpoint/{k}.json')
            digest=rec.pop('checksum')
            assert ident(rec)==digest and key(pid,rec['x'])==rec['key']==k and rec['protocol']==pid
            data.append(rec)
        interrupted=read(next(oldpart.glob('*.scf.json')))
        ee=[t['electronic'] for t in data+[interrupted]]
        fock=sum(b['scf_control']['convergence_fock_calls'] for b in ee)
        info=cert_fields(c)
        if c:
            assert spectrum_ok(c) and inspect_mode(c)['qualified']
            info.update(mode_dxi=inspect_mode(c)['dxi'])
        else:info=dict(E_Eh=data[0]['E'],gR=norm(data[0]['g']))
        times={}
        for line in (p/f'{tag}.logs/events.jsonl').read_text().splitlines():
            event=json.loads(line);times[event['session']]=event['elapsed_s']
        assert len(times)==2
        add('G2/'+tag,'job',observed_s=sum(times.values()),logical=len(keys),physical=len(keys)+1,interrupted=1,scf=len(ee),
            disk_replayed_after_restart=sm['reused'],fock=fock,scf_fail=0,cap=a['budget'],
            status=sm['r314_status'],wall_resume_s=sm['seconds'],peak_resume_MiB=sm['peak_RSS_MiB'],
            PID=pid,**info)
        audit[tag]=dict(interrupted_key=interrupted['key'],replayed=sm['reused'],accounting=a,
            residual_max=max(u['residual'] for u in ee),gap_min=min(min(u['scf_control']['orbital_gaps_Eh']) for u in ee),
            evidence=str(p.relative_to(raw)))
def history():
    for name,t in read(raw/'G1/nh3.json').items():
        add(name,'replay',status='identical',physical=0,lookups=t['lookups'],cm1_first=t['freq'],gR=t['g'],overlap=t['mode_overlap'])
    for tag in ('Q01','Q02','Q02c','Q02d'):
        a=read(old/f'G4/{tag}.json')
        add('Si/'+tag,'historical',status=a['status'],logical=a['new_calls'],physical=0,gR=a['gradient'],cap=a['cap'])
    for i,t in enumerate(read(raw/'G1/grid_benchmark.json')['rows']):
        for k in ['R22','P01','portfolio']:
            u=t[k]
            add('grid/'+str(i)+'/'+t['surface'],'synthetic_control',variant='Q02-local' if k=='P01' else k,
                logical=u['calls'],approved=u['success'],physical=0,status=u['status'])
    for seed in (3140210,3140299):
        for t in read(raw/f'G1/ablation_{seed}.json'):
            add(str(seed)+'/'+t['case'],'analytic',variant=t['policy'],logical=t['calls'],physical=0,
                status=t['status'],approved=t['approved'],distance=t['distance'])
def job(f):
    a=read(f);idx=a['job'];p=f.parent
    logs=a['measure'];h=a.get('history',[])
    fresh=[b for b in logs if b['source']=='fresh'];ok=[t for t in h if t['accepted']]
    attempts=(p/'attempts.txt').read_text().splitlines() if (p/'attempts.txt').exists() else []
    m={z['key']:z for z in logs}
    for k,v in m.items():
        rec=read(p/'checkpoint'/(k+'.json'));digest=rec.pop('checksum')
        assert ident(rec)==digest and rec['protocol']==a['pid'] and key(a['pid'],rec['x'])==k
        assert v['x']==rec['x'] and v['E']==rec['E']
    assert len(fresh)==a['physical']
    c=a.get('certificate')
    if a.get('success') and 'irc' not in a:assert spectrum_ok(c) and c['index']==1 and c['gradient_norm']<=1e-5
    spec=cert_fields(c);route=[]
    if 'seed' in a:
        x=np.array(a['seed']);route=[m[key(a['pid'],x)]]
        for t in ok:
            if 'trial_bohr' in t:z=t['trial_bohr']
            else:
                q=np.array(t['x_trial']) if 'x_trial' in t else np.array(t['x'])+t['step']
                z=x+(np.array(a['Q'])@q).reshape(x.shape)
            route.append(m[key(a['pid'],z)])
        best=min(route,key=lambda b:b['g'])
        final=route[-1]
        spec.update(best_gR=best['g'],final_accepted_gR=final['g'],E_accepted=final['E'],best_key=best['key'])
        els=driver.parse(p/'job.inp')['elements']
        xyz=''.join(f"{len(els)}\n{idx} E={b['E']} Eh |G|={b['g']} Eh/bohr {b['key']}\n"+
             ''.join(t+' '+' '.join(f'{v:.17g}' for v in r)+'\n' for t,r in zip(els,np.array(b['x'])*.529177210903)) for b in route)
        (p/'accepted.xyz').write_text(xyz)
    costs=dict(physical=len(attempts),logical=a['logical'],cap=a['cap'],prefix=a['prefix'],disk_hits=len(logs)-len(fresh),
          scf=len(fresh),uncompleted=len(attempts)-len(fresh),
          fock=sum(z['fock'] for z in fresh),SCF_iterations=sum(z['iterations'] for z in fresh),
          requests=a['accounting']['requests'],cert_calls=(a['logical']-a['prefix']-a['search_calls']) if 'search_calls' in a else None,
          wall_s=a['seconds'],rss_KiB=a['rss_KiB'],
          median_warm_Eg_s=np.median([b['seconds'] for b in fresh[1:]]) if len(fresh)>1 else None,
          max_scf_residual=max((b['residual'] for b in logs),default=None),
          gap_min_Eh=min((b['gap'] for b in logs),default=None),ERI_ranks=str(a['accounting']['eri_ranks']))
    if 'irc' in a:
        for j,r in enumerate(a['irc'].get('branches',[])):
            add(idx+'/'+str(j),'branch',status=r['status'],level=r['level'],sign=r['sign'],points=len(r['path']),**cert_fields(r.get('endpoint')))
    hvp={'G3/refresh':21,'G3/soft':4,'G3/probe':4}.get(idx,0)
    aud=(c or {}).get('audits',[])
    costs.update(model_pairs=hvp,cert_pairs=sum(len(r['raw'])+len(r.get('probes',[])) for r in aud),
        corrections=sum(len(r.get('transverse') or []) for r in h),
        continuation=sum('profile' in r for r in h))
    add(idx,'job',variant=a.get('variant'),status=a['status'],approved=a.get('target',a['success']),PID=a['pid'],
        accepted=len(ok),not_accepted=len(h)-len(ok),charts=a.get('charts'),mode_overlap=a.get('identity',{}).get('mode_overlap'),
        distance=a.get('identity',{}).get('distance'),**costs,**spec)
    audit[idx]=dict(costs=costs,status=a['status'],error=a.get('error'),route=route,
        B0=a.get('B0'),history=h,source=f.relative_to(raw).as_posix(),PID=a['pid'],
        identity=a.get('identity'),chemical=a.get('chemical'),probes=a.get('probes'),refresh=a.get('refresh'),observations=a.get('observations'))
if __name__=='__main__':
    history();references()
    for f in sorted(raw.glob('G[234]/*/data.json')):job(f)
    for seed in ('near','hold'):
        a,b=[read(raw/f'G2/{seed}_{v}/data.json') for v in ('Q02','AB')]
        for field in ['pid','m','input','B0','Q','policy','cap','reserve','seed']:assert a[field]==b[field],field
    total=sum(t['physical'] for t in rows if t['scope']=='job')
    assert total<=1200
    print('attempts',total)
    for t in rows:
        if t['scope']=='job':print(t['job'],t['status'],t['logical'],t['physical'],t.get('best_gR'))
    audit['total_attempts']=total
    audit['diagnosis']=read(raw/'G3/diagnosis.json')
    save_json(out/'Q021_RECOVERY.json',audit)
    with open(out/'Q021_RESULTS_FINAL.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)),lineterminator='\n')
        w.writeheader();w.writerows(rows)
