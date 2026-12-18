from evidence import *
rows=[];reports={}
for d in sorted(raw.glob('*/*/data.json')):
    a=read(d)
    result=a.get('result',{});irc=result.get('irc',{})
    obj=raw/'audit'/d.parent.name/'result.json'
    approved=bool(obj.is_file() and read(obj)['connected'] and d.parent.name in ('AlOH_bdf','HCN_bdf'))
    fresh=[r for r in a['measure'] if r['source']=='fresh']
    name=d.parent.name
    status='interrupted' if name in ('trans_relax','trans_ward') else a.get('status','interrupted')
    rows.append(dict(job=a['job'],status=status,connection_approved=approved,logical=a['logical'],new=a['physical'],
        disk=a['accounting']['unique_successful_Eg']-a['physical'],seconds=a['seconds'],KiB_process=a['rss_KiB'],
        median_sec_new=np.median([u['seconds'] for u in fresh]) if fresh else '',
        max_res=max([u['residual'] for u in a['measure']],default=None),
        gap_min=min([u['gap'] for u in a['measure']],default=None),
        max_scf=max([u['iterations'] for u in a['measure']],default=None),
        rank_count=len(a['accounting']['eri_ranks']),protocol=a['pid']))
    if name in ('SiOSi','SiOAl','SiOAl_anion'):
        if len(a.get('points',[]))<7:
            reports[name]=dict(status=status,reason=a.get('error'));continue
        test=a['points'];c=test[0];h,k=a['curvature']
        reports[name]=dict(status=status,origin=c,stencils=[h,k],
            delta_E_plus=test[6]['E']-c['E'],delta_E_minus=test[5]['E']-c['E'],
            gradient_error=[abs(y['first']-c['slope']) for y in [h,k]],
            curvature_disagreement=[abs(y['from_energy']-y['from_gradient']) for y in [h,k]])
    if name=='SiOH4_profile':reports[name]=dict(status=status,profile=a['profile'],shift=a.get('shift'))
table('IM01_JOBS.csv',rows)
save_json(out/'IM01_Si_Al.json',reports)
cli=[]
for f in sorted((raw/'controls').glob('*/result.json')):
    a=read(f)
    cli.append(dict(name=f.parent.name,seconds=a['seconds'],max_RSS_KiB=a['peak_KiB'],Eg=a['accounting']['attempted_new_Eg'],
        status=a['status'],local=a['local'],connected=a['connected'],protocol=a['accounting']['protocol']))
table('IM01_CLI.csv',cli)
# Prefixes retained after interruptions, independent of the last process counter.
prefixes=[]
for part,dest in [('interrupted/SiOSi','bridge/SiOSi'),('interrupted/SiOH4_profile','bridge/SiOH4_profile'),
                  ('interrupted/AlOH_bdf','transfer/AlOH_bdf'),('restart2/SiOAl_anion','bridge/SiOAl_anion'),
                  ('restart2/SiH2O_bdf','transfer/SiH2O_bdf'),('restart2/SiOH4_center','bridge/SiOH4_center')]:
    a=raw/'audit'/part
    b=raw/dest
    old=[json.loads(t) for t in (a/'evaluations.jsonl').read_text().splitlines()]
    new=[json.loads(t) for t in (b/'evaluations.jsonl').read_text().splitlines()]
    assert len(new)>=len(old)
    for u,v in zip(old,new[:len(old)],strict=True):
        assert v['source']=='local' and all(u[k]==v[k] for k in ('key','E','x','g'))
        assert (a/'checkpoint'/(u['key']+'.json')).read_bytes()==(b/'checkpoint'/(v['key']+'.json')).read_bytes()
    prefixes.append(dict(archive=part,job=dest,confirmed=len(old),prior_new=sum(y['source']=='fresh' for y in old),verified=True))
for first,second in [('one_shot','one_shot_resumed'),('one_shot_resumed','one_shot_final')]:
    a=raw/'controls'/first
    b=raw/'controls'/second
    old=[f for f in (a/'checkpoint').glob('*.json') if not f.name.endswith('.scf.json')]
    ct=0
    for f in old:
        dest=b/'checkpoint'/f.name
        if dest.is_file():
            assert f.read_bytes()==dest.read_bytes()
            ct+=1
    assert ct==len(old)
    prefixes.append(dict(archive=first,job=second,confirmed=ct,prior_new='',verified=True))
table('IM01_RESTARTS.csv',prefixes)
