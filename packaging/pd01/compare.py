"""Audit science and timing from independent lanes. Does not evaluate the PES."""
from pathlib import Path
import csv,sys,json,hashlib,re,statistics,collections
before,after,io,dest=map(Path,sys.argv[1:])
dest.mkdir(parents=True,exist_ok=True)
def get(q):return json.loads(q.read_text())
def arr(a):
    if isinstance(a,list):
        for k in a:yield from arr(k)
    else:yield a
def delta(x,y):
    if x is None and y is None:return None
    u=list(arr(x));v=list(arr(y))
    assert len(u)==len(v)
    return max((abs(a-b) for a,b in zip(u,v)),default=0)
def table(name,rows):
    with (dest/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def fields(r):
    c=r.get('certificate',{})
    paths=r.get('irc',{}).get('branches',[])
    return dict(E_Eh=c.get('E',r.get('E')),x_bohr=c.get('geometry_bohr',r.get('x')),
                gradient_Eh_bohr=r.get('g'),gradient_norm=c.get('gradient_norm'),
                freq_cm1=c.get('frequencies_cm1'),Hmw=c.get('projected_hessian'),
                mode=c.get('unstable_mode'),irc_path=[[p['cartesian_bohr'] for p in b['path']] for b in paths],
                irc_E=[[p['E'] for p in b['path']] for b in paths],irc_end=[b['endpoint']['E'] for b in paths])
out=[];dif=[]
for case in ['plan0','plan1','plan2','cold','warm0','warm1','warm2','opt','PBE','PBE0','sc01','sc02','nh3','ADV','MR','freq','irc']:
    a,b=[get(root/(case+'.metrics')) for root in (before,after)]
    assert a['exit']==b['exit']==0
    out.extend([dict(profile=k,**v) for k,v in [('upstream',a),('PD01',b)]])
    if case.startswith('plan'):continue
    x=get(before/case/('opt.results/r314/result.json' if case=='opt' else 'result.json'))
    y=get(after/case/'result.json')
    assert x['status']==y['status'] and x.get('local')==y.get('local') and x.get('connected')==y.get('connected')
    assert x['accounting']['native_new_evaluations']==y['accounting']['native_new_evaluations']
    m,n=fields(x),fields(y)
    err={k:delta(m[k],n[k]) for k in m}
    dif.append(dict(case=case,status=y['status'],Eg=y['accounting']['native_new_evaluations'],energy=n['E_Eh'],**err))
table('TIMING.csv',out);table('PARITY.csv',dif)
assert all((v is None or v==0) for r in dif for k,v in list(r.items())[4:])
for group in ['plan','warm','cold','irc','MR','sc02']:
    print(group,[[round(statistics.median(q[k] for q in out if q['case'].startswith(group) and q['profile']==p),4) for k in ('wall','cpu','rss_kib','files','bytes')] for p in ['upstream','PD01']])
observed={}
for name in ('old','pd'):
    counts=collections.Counter();files=set()
    with (io/(name+'.trace')).open(errors='replace') as f:
        for l in f:
            m=re.match(r'^\d+\s+(openat|read|write|connect|execve)\(',l)
            if not m:continue
            op=m[1];counts[op]+=1
            if op in ('read','write') and (s:=re.search(r'= (\d+)$',l)):counts[op+'_bytes']+=int(s[1])
            if op=='openat' and (s:=re.search(r'"/[^"]*/(engine|research)/([^"]+\.py)"',l)):files.add(s[1]+'/'+s[2])
    observed[name]=dict(counts=counts,python=sorted(files))
    print(name,counts,len(files))
(dest/'TRACE.json').write_text(json.dumps(observed,indent=2)+'\n')
