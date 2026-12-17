"""Job totals, branch and logical-policy rows are explicitly disjoint scopes."""
from evidence import *
from silicon import total
fields="""job scope policy seed branch level budget new_Eg requests cache_hits refusals records SCF_iterations fock stability_fock max_scf_residual gap_min_Eh rigid_max accepted rejected recoveries radius_last g_cart index first_cm1 mode_overlap E_Eh path_err_MW endpoint_err_MW barrier_Eh alerts TS_FREQ_Eg launch_Eg endpoint_FREQ_Eg electronic wall_s peak_process_KiB success reason protocol""".split()
def rows():
    data=read(out/'Q02_AUDIT.json')['electronic']
    records=[];recovery={};comparisons={}
    def emit(**kw):
        row={**common,**kw}
        assert set(row)<=set(fields)
        records.append({k:'NA' if row.get(k) is None else row[k] for k in fields})
    def electronic():
        e=data.get(label,{})
        return dict(records=e.get('records'),SCF_iterations=e.get('iterations'),fock=e.get('fock'),stability_fock=e.get('stability_fock'),
            max_scf_residual=e.get('max_residual'),rigid_max=e.get('rigid'),gap_min_Eh=e.get('gap_min'),
            electronic=('checked' if e['passed'] else 'inconsistent') if e else None)
    def spectrum(c):
        if not c:return {}
        d=dict(E_Eh=c.get('E'),g_cart=c.get('gradient_norm'),index=c.get('index'),first_cm1=c.get('frequencies_cm1',[None])[0])
        if c.get('index')==1 and len(c['masses_u'])==4:
            d['mode_overlap']=match(c,cert('WT' if label.startswith('G3') else 'TS'))['mode_overlap']
        return d
    def attempts(key,epochs):
        if not epochs:return {}
        recovery[key]=[{k:v for k,v in a.items() if k in ('status','models','history','wrong_stationary','transported_prior','transport_min_overlap','recoveries','escapes','gradient_norm')} for a in epochs]
        a={k:sum(x.get(src,0) for x in epochs) for k,src in [('accepted','accepted_steps'),('rejected','rejected_steps'),('recoveries','recoveries')]}
        h=[v for x in epochs for v in x.get('history',[])]
        if h:a['radius_last']=h[-1].get('radius')
        return a
    for f in sorted(raw.glob('*/*/run.adts/run.summary.json')):
        p=f.parents[1];label=p.relative_to(raw).as_posix()
        s=read(f);stats=read(p/'run.json')
        r=result(p) if (f.parent/'run.results/r314/result.json').exists() else {}
        a=r.get('accounting',{})
        common=dict(job=label,seed=str(p.relative_to(raw)/'run.inp'),policy=s['version']+' '+s['task'],protocol=s.get('protocol'))
        n=s['new_evaluations']
        search=[j['result'] for j in r.get('attempts',[]) if 'result' in j]
        epochs=[ep for j in search for ep in j.get('epochs',[])]
        irc=r.get('irc') or {}
        branches=irc.get('branches',[])
        freq=(search[0].get('certificate') or {}).get('new_Eg') if search else (r.get('certificate') or {}).get('new_Eg')
        if label.startswith('G1/base_'):freq=30  # independent stencils at the accepted center
        if label.startswith('G0/'):freq=31
        emit(scope='job',budget=a.get('budget'),new_Eg=n,requests=a.get('requests'),
            cache_hits=a.get('requests')-n if a and not stats['exit_code'] else None,refusals=a.get('geometry_refusals'),
            wall_s=stats['wall'],peak_process_KiB=stats['peak_process_KiB'],success=stats['exit_code']==0,
            reason=s['status']+'/'+str(r.get('status')),TS_FREQ_Eg=freq if not label.startswith('G5') else None,
            launch_Eg=irc.get('launch_new_calls'),**spectrum(r.get('certificate')),**electronic(),**attempts(label,epochs))
        if not branches:continue
        detail=read(p/'comparison.json') if (p/'comparison.json').exists() else metrics(p)
        comparisons[label]=dict(**detail,launch=irc.get('launch'),shared_saddle_recheck=irc.get('saddle_new_calls') if epochs else None)
        for i,b in enumerate(branches):
            mm=detail['branches'][i]
            pair=detail['paired'][i//2] if detail['paired'] else {}
            emit(scope='branch',policy=b['settings']['integrator'],branch=b['sign'],level=b['level'],new_Eg=b['new_calls'],
                accepted=b.get('accepted'),rejected=len(b.get('rejections',[])),path_err_MW=pair.get('path'),endpoint_err_MW=pair.get('end'),
                alerts=mm['alerts'],barrier_Eh=mm['barrier'] if b.get('endpoint') else None,endpoint_FREQ_Eg=b.get('endpoint_new_calls'),
                success=mm['endpoint']==0,reason=b['status'],**dict(dict(E_Eh=mm['energy'],g_cart=mm['g']),**spectrum(b.get('endpoint'))))
    for f in sorted(raw.glob('ref/*/data.json')):
        s=read(f);label='ref/'+s['label'];n=s['attempts']
        common=dict(job=label,seed=label+'/ref.inp',protocol=s['protocol'],policy=s['label'])
        a=s.get('accounting',{})
        req=a.get('requests',len(s['points'])+len(s.get('replayed',[])))
        emit(scope='job',new_Eg=n,requests=req,cache_hits=req-n,wall_s=s['seconds'],peak_process_KiB=s['peak_process_KiB'],
            reason=s.get('error','API completed'),success='error' not in s,**electronic(),**spectrum(s.get('certificate')),
            **attempts(label,[s['search']] if 'search' in s else []))
        if s['label'] in ('launch','waterLaunch','segment'):
            comparisons[label]={k:v for k,v in s.items() if k not in ('plan','points','coarse','fine')}
        for name,t in s.get('policies',{}).items():
            emit(scope='logical',policy=name,new_Eg=t['new_calls'],requests=t['requested'],budget=t['cap'],wall_s=t['seconds'],
                success=t['success'],reason=t['status'],**dict(dict(g_cart=t.get('gradient'),E_Eh=t.get('E')),**spectrum(t.get('certificate'))),
                **attempts(label+'/'+name,t['epochs']))
    for label,why in [('G0/parser_refusal','unsupported explicit branch controls'),('G5/lock','locked resume')]:
        common=dict(job=label,seed=label+'/run.inp')
        emit(scope='guard',reason=why,success=False)
    assert sum(int(r['new_Eg']) for r in records if r['scope']=='job')==total()<=3500
    with open(out/'Q02_RESULTS.csv','w') as stream:
        w=csv.DictWriter(stream,fieldnames=fields,lineterminator='\n');w.writeheader();w.writerows(records)
    gas=[result(raw/f)['irc']['branches'][0] for f in ('G0/base','G2/direct')]
    baseline,current=[v['path'] for v in gas]
    comparisons['common_minus_coarse']=dict(Eg=[b['new_calls'] for b in gas],order=['Q01','Q02'],
        path=polyline_distance(*[[p['q'] for p in b['path']] for b in gas]),
        dE=abs(baseline[-1]['E']-current[-1]['E']),
        endpoint=align(*[np.array(b['path'][-1]['cartesian_bohr']) for b in gas],np.array(cert('TS')['masses_u']))[0])
    for g,n in [('G2','NH3'),('G3','W')]:
        c=cert(n)
        ref=np.array(c['geometry_bohr'])
        for label in (g+'/direct',g+'/chain'):
            endpoints=[]
            for b in result(raw/label)['irc']['branches']:
                a=b['endpoint']; x=np.array(a['geometry_bohr'])
                dist=[align(t,ref,np.array(c['masses_u']))[0] for t in (x,x[[0,2,1,3]])]
                endpoints.append(dict(level=b['level'],sign=b['sign'],labelled=dist[0],exchanged=dist[1],
                    dE=a['E']-c['E'],max_abs_cm=max(abs(np.asarray(a['frequencies_cm1'])-c['frequencies_cm1']))))
            comparisons[label]['minimum_Q01']=endpoints
    comparisons['analytical']=read(raw/'G2/analytic/results.json')['integration_benchmark']
    save_json(out/'Q02_RECOVERY.json',recovery)
    save_json(out/'Q02_IRC_COMPARISONS.json',comparisons)
if __name__=='__main__':rows()
