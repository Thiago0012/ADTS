"""Independent audit of the four sampled paths in mass coordinates."""
from identity import *
import csv
from freq_r314 import chart
from irc_r314 import polyline_distance
def metrics(p):
    r=result(p)
    a=r['irc']
    m=np.array(a['masses_amu'])
    b=a['branches']
    s=read(p/'run.adts/run.summary.json')
    files=p/'run.adts/.adts_work/run/checkpoint'
    full=len(b)==4 and all(t.get('endpoint',{}).get('kind')=='minimum' for t in b)
    out=dict(status=a['status'],branches=[],paired=[],calls=s['new_evaluations'])
    stable=True
    for t in b:
        path=t['path']
        if not path:continue
        y=np.array(path[-1]['cartesian_bohr'])
        c=t.get('endpoint') or {}
        mx=max(np.diff([v['E'] for v in path]),default=None)
        md=dict(sign=t['sign'],level=t['level'],points=len(path),status=t['status'],arc=path[-1]['arc'],g=path[-1]['stationarity_norm'],height=height(y),
                largest_dE=mx,energy=path[-1]['E'],barrier=path[0]['E']-path[-1]['E'],alerts=sum(w.get('warning',False) for w in t.get('warnings',[])),
                endpoint=c.get('index'),probes=len(t.get('warnings',[])),new_calls=t['new_calls'],FREQ=t.get('endpoint_new_calls'))
        out['branches'].append(md)
        if full:
            stable&=spectrum_ok(c) and c['protocol']==s['protocol'] and md['g']<=1e-5 and mx<=1e-8 and md['barrier']>0
            for v in path:
                z=read(files/(v['evaluation_id']+'.json'))
                assert z['x']==v['cartesian_bohr'] and z['E']==v['E'] and z['protocol']==s['protocol']
    if not full:return out
    for i in (0,2):
        u,v=b[i:i+2]
        def sample(t):
            path=t['path']
            arc=np.array([p['arc'] for p in path])
            assert np.all(np.diff(arc)>0)
            # Diagnostics only. No interpolated point can be a native sample.
            grid=np.linspace(0,arc[-1],201)
            def interp(vals):return np.column_stack([np.interp(grid,arc,q) for q in np.array(vals).T])
            x=interp([p['q'] for p in path])
            d=np.diff(x,axis=0)
            return x,d/norm(d,axis=1)[:,None],np.interp(grid,arc,[p['E'] for p in path])
        X,D,E=sample(u);Y,F,G=sample(v)
        s1,s2=[t['path'][-1] for t in (u,v)]
        e=abs(s1['E']-s2['E'])
        dist=align(np.array(s1['cartesian_bohr']),np.array(s2['cartesian_bohr']),m)[0]
        patherr=polyline_distance(*[[p['q'] for p in t['path']] for t in (u,v)])
        out['paired'].append(dict(path=patherr,end=dist,dE=e,arc_sample_max=norm(X-Y,axis=1).max(),
             max_tangent_deg=np.rad2deg(np.arccos(np.clip((D*F).sum(axis=1).min(),-1.,1.))),profile_max_Eh=max(abs(E-G))))
        stable&=patherr<=.005 and dist<=.002 and e<=1e-6
    x,y=[np.array(b[j]['path'][-1]['cartesian_bohr']) for j in (1,3)]
    out.update(labelled=align(x,y,m)[0],H_exchange=align(x[[0,2,1,3]],y,m)[0])
    out['saddle']=match(r['certificate'],cert('WT' if 'molecular_frame' in s else 'TS'))
    out.update(passed=bool(stable and out['saddle']['passed'] and height(x)*height(y)<0
                           and out['labelled']>.002 and out['H_exchange']<=.002 and a['status']=='empirical_irc_agreement'))
    return out
if __name__=='__main__':
    for name in sys.argv[1:]:
        a=metrics(raw/name)
        save_json(raw/name/'comparison.json',a)
        print(name,a.get('passed'),a.get('labelled'),a.get('H_exchange'),a['paired'])
