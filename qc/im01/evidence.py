"""Independent reconstruction from raw records. Any failure aborts publication."""
from pathlib import Path
import os,numpy as np,sys,hashlib,json,csv
from numpy.linalg import norm
root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'engine/R12'),str(root/'qc/q02')]
from integrated_r314 import distance,save_json
from irc_r314 import polyline_distance
from freq_r314 import spectrum_ok
from identity import align,match,height
raw=Path(os.environ['LAB'])/'raw';out=root/'qc/im01/results';out.mkdir(exist_ok=True)
def read(f):return json.loads(f.read_text())
def table(name,a):
    with (out/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=a[0]);w.writeheader();w.writerows(a)
def record(cache,pid,x):
    key=hashlib.sha256(pid.encode()+np.asarray(x,dtype='<f8').tobytes()).hexdigest()
    data=read(cache/(key+'.json'));el=data['electronic']
    assert data['protocol']==pid and data['key']==key and np.array_equal(data['x'],x)
    assert 0<=el['residual']<1e-8 and min(el['scf_control']['orbital_gaps_Eh'])>0
    return data
def check(cache,c,idx,pid):
    assert spectrum_ok(c) and c['protocol']==pid and c['index']==idx and c['gradient_norm']<=1.e-5 and not c['unresolved']
    x=np.array(c['geometry_bohr']);m=np.array(c['masses_u'])
    n=x.size-(5 if c['geometry_status']=='linear_numerical' else 6)
    assert c['dimension']==n and len(c['samples'])>=4*n+1
    for a in c['samples']:
        d=record(cache,pid,a['x'])
        assert np.array_equal(a['g'],d['g']) and a['E']==d['E']
    assert c['E']==c['samples'][0]['E'] and np.array_equal(c['samples'][0]['x'],x)
    H=np.asarray(c['projected_hessian']);Q=np.asarray(c['chart_Q']);C=np.array(c['cartesian_modes'])
    w=np.linalg.eigvalsh(H)
    np.testing.assert_allclose(np.sign(w)*np.sqrt(abs(w))*5140.4871436115645,c['frequencies_cm1'],atol=1e-6,rtol=1e-10)
    M=np.repeat(m,3)[:,None];U=Q.T@(M*C)
    assert norm(C.T@(M*C)-np.eye(n))<1e-8 and norm(H@U-U*w)<1e-8
    assert norm(H-H.T)<1e-10 and np.count_nonzero(w<0)==idx
    assert abs(norm(c['samples'][0]['g'])-c['gradient_norm'])<1.e-12
    if idx==1:
        assert norm(np.asarray(c['unstable_mode']).ravel()-C[:,0])<1.e-9
    elif idx>1:
        assert c['kind']=='higher_index' and c['unstable_mode'] is None
        assert all(hi<0 for lo,hi in c['eigenvalue_intervals'][:idx])
    return n
def coord(name,x):
    if name.startswith('NH3'):return height(x)
    if name.startswith(('cis','trans')):
        u=x[1]-x[0];u=u/norm(u)
        a=x[2]-x[0];b=x[3]-x[1]
        return np.arctan2(u@np.cross(a,b),a@b-(a@u)*(b@u))
    return norm(x[0]-x[2])-norm(x[1]-x[2])
def validate(name,cache,r):
    assert r['connected'] and r['audit']['supported'] and r['status']=='connected'
    pid=r['protocol'];c=r['certificate'];ts=check(cache,c,1,pid)
    b=r['irc'];m=np.array(c['masses_u']);X=np.array(c['geometry_bohr']);v=np.asarray(c['unstable_mode'])
    assert c['E']==b['saddle_certificate']['E'] and np.array_equal(X,b['origin_bohr'])
    assert len(b['branches'])==4
    vals=[];steps=[];endpoints=[];ne=[]
    for j,t in enumerate(b['branches']):
        assert t['sign']==(-1 if j<2 else 1) and t['level']==j%2
        endpoint=r['audit']['endpoints'][j].get('linear',t['endpoint'])
        ne.append(check(cache,endpoint,0,pid));endpoints.append(endpoint)
        assert endpoint['E']<c['E'] and not any(x.get('warning') for x in t['warnings'])
        last=np.inf;arc=-1.
        for f in t['path']:
            y=np.array(f['cartesian_bohr']);d=record(cache,pid,y)
            assert d['E']==f['E']<last and f['arc']>arc
            assert norm((y-X).ravel()*np.repeat(np.sqrt(m),3)-f['q'])<1e-10
            assert norm(np.array(d['g']).ravel()/np.repeat(np.sqrt(m),3)-f['gradient_mw'])<1e-10
            last=f['E'];arc=f['arc']
            steps.append(dict(case=name,sign=t['sign'],level=t['level'],arc_signed=t['sign']*arc,
                 E_Eh=last,dE_kcal_mol=(last-c['E'])*627.509474,gR=norm(d['g']),coordinate=coord(name,y),key=d['key']))
        assert distance(y,endpoint['geometry_bohr'],m)<=.002 and abs(last-endpoint['E'])<=1.e-6
        vals.append(coord(name,np.asarray(endpoint['geometry_bohr'])))
    errs=[]
    for i in (0,2):
        a,e=endpoints[i:i+2]
        assert distance(a['geometry_bohr'],e['geometry_bohr'],m)<=.002 and abs(a['E']-e['E'])<=1e-6
        err=polyline_distance(*[[f['q'] for f in t['path']] for t in b['branches'][i:i+2]])
        assert err<=.005;errs.append(err)
    assert vals[0]*vals[1]>0 and vals[2]*vals[3]>0 and vals[1]*vals[3]<0
    assert distance(endpoints[1]['geometry_bohr'],endpoints[3]['geometry_bohr'],m)>.002
    derivative=(coord(name,X+1.e-5*v)-coord(name,X-1.e-5*v))
    if name.startswith(('cis','trans')):derivative=np.arctan2(np.sin(derivative),np.cos(derivative))
    derivative/=.00002
    assert abs(derivative)>1.e-3
    summary=dict(case=name,integrator=r['integrator'],Eg=r.get('stage_Eg',r['accounting']['attempted_new_Eg']),
        E_TS_Eh=c['E'],gR=c['gradient_norm'],imag_cm1=c['frequencies_cm1'][0],modes=ts,
        modes_minus=ne[1],modes_plus=ne[3],coord_minus=vals[1],coord_TS=coord(name,X),coord_plus=vals[3],
        dcoord_mode=derivative,barrier_minus=(c['E']-endpoints[1]['E'])*627.509474,
        barrier_plus=(c['E']-endpoints[3]['E'])*627.509474,max_path_error=max(errs),
        max_endpoint_error=max(b['endpoint_errors']),max_dE=max(abs(endpoints[i]['E']-endpoints[i+1]['E']) for i in (0,2)),hess_indicator=c['error_indicator'])
    return summary,steps
def compare(a,b):
    c=match(a['certificate'],b['certificate']);assert c['passed']
    if 'irc' in a and 'irc' in b:
        m=np.array(a['certificate']['masses_u'])
        dist,R=align(np.array(a['x']),np.array(b['x']),m)
        left=a['irc']['branches'];right=b['irc']['branches']
        if distance(left[1]['endpoint']['geometry_bohr'],right[1]['endpoint']['geometry_bohr'],m)>.002:
            right=right[2:]+right[:2]
        ds=[];path=[]
        for u,v in zip(left,right,strict=True):
            ds.append(distance(u['endpoint']['geometry_bohr'],v['endpoint']['geometry_bohr'],m))
            path.append(polyline_distance([(np.array(f['q']).reshape(-1,3)@R).ravel() for f in u['path']],[f['q'] for f in v['path']]))
        assert max(ds)<=.002 and max(path)<=.005
        c.update(ends=ds,paths=path)
    return c
def primary():
    p=raw/'controls'
    for tag,names in [('old',['NH3_full','NH3_optts','NH3_freq','NH3_connect']),('new',['integrated','saddle','freq','irc'])]:
        a,*rest=[read(p/n/'result.json') for n in names]
        rows=[compare(a,r) for r in rest]
        for name,r in zip(names,[a,*rest]):check(p/name/'checkpoint',r['certificate'],1,r['protocol'])
        save_json(out/f'IM01_split_{tag}.json',rows)
        print(tag,rows[-1])
if __name__=='__main__':
    primary()
    collection=[('NH3_initial_'+name,raw/'controls'/name/'checkpoint',read(raw/'controls'/name/'result.json')) for name in ('integrated','irc','NH3_full','NH3_connect')]
    for p in sorted((raw/'audit').glob('*/result.json')):
        r=read(p)
        if p.parent.name in ('negative_resume','replayed','replay_NH3'):
            if p.parent.name=='negative_resume':
                assert not r['connected'] and 'incompatible restart' in r['error']
            else:
                assert r['accounting']['native_new_evaluations']==0 and r['connected']
            continue
        if 'network' in r:
            for i,tag in enumerate(['trans_tight','cis_tight']):
                z=read(p.parent/f'seed_{i:02d}'/'result.json')
                if z['connected']:collection.append((tag,p.parent/'checkpoint',z))
            continue
        if not r['connected']:continue
        sub='torsion' if p.parent.name.startswith(('cis','trans')) else 'transfer'
        collection.append((p.parent.name,raw/sub/p.parent.name/'checkpoint',r))
    sums=[];profiles=[]
    repeat=raw/'controls/one_shot_final'
    if (repeat/'result.json').exists():
        for j,label in enumerate(['trans_repeat','cis_repeat']):
            f=repeat/f'seed_{j:02d}'/'result.json'
            if f.is_file() and read(f)['connected']:
                collection.append((label,repeat/'checkpoint',read(f)))
    for path in (raw/'audit').glob('precision_network/seed_*/result.json'):
        r=read(path)
        if r['connected']:
            source=raw/'controls'/('rescue' if path.parent.name=='seed_00' else 'precision/seed_01')
            prior=read(source/'result.json')
            assert r['certificate']['samples']==prior['certificate']['samples']
            assert all(a['path']==b['path'] for a,b in zip(r['irc']['branches'],prior['irc']['branches'],strict=True))
    for name,cache,r in collection:
        a,b=validate(name,cache,r);print(name,a['imag_cm1'],a['coord_minus'],a['coord_plus'])
        sums.append(a);profiles.extend(b)
    table('IM01_INITIAL_AUDIT.csv',sums)
    accepted=[r for r in sums if r['case'] in ('AlOH_bdf','HCN_bdf')]
    ext=raw/'audit/extended'
    for label,job in [('NH3_integrated','NH3'),('NH3_separate','irc'),('trans','network/seed_00'),('cis','network/seed_01')]:
        folder=ext/job
        r=read(folder/'result.json')
        assert r['audit']['coverage']=='full_at_monitors'
        assert all(z['dimension']==z['sampled'] and not z['warning'] for z in r['audit']['additional_probes'])
        row,profile=validate(label,(folder if label.startswith('NH3') else ext/'network')/'checkpoint',r)
        accepted.append(row);profiles.extend(profile)
    if (ext/'HCN/result.json').exists():
        r=read(ext/'HCN/result.json')
        if r['connected']:
            row,profile=validate('HCN_release',ext/'HCN/checkpoint',r)
            accepted.append(row);profiles.extend(profile)
    table('IM01_VALIDATED.csv',accepted);table('IM01_PROFILES.csv',profiles)
