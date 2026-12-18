"""Check all SiH2O endpoints and path samples independently, retaining the veto."""
from audit import *
from evidence import record,coord
def veto():
    p=raw/'SiH2O_evd_path'
    a=read(p/'result.json');b=a['irc'];pid=a['protocol'];ts=a['certificate']
    assert not a['connected'] and not b['edges'] and a['status']=='transverse_review'
    assert len(b['branches'])==4
    rows=[];ends=[]
    for t in b['branches']:
        c=t['endpoint'];assert check(p/'checkpoint',c,0,pid)==6
        last=float('inf')
        for f in t['path']:
            z=np.array(f['cartesian_bohr'])
            data=record(p/'checkpoint',pid,z)
            assert last>f['E']==data['E'];last=f['E']
            rows.append(dict(sign=t['sign'],level=t['level'],arc=t['sign']*f['arc'],E=f['E'],
                             dE_kcal=(f['E']-ts['E'])*627.509474,coordinate_bohr=coord('SiH2O',z),
                             gradient=np.linalg.norm(data['g']),key=data['key'],status='transverse_review'))
        ends.append(dict(sign=t['sign'],level=t['level'],E=c['E'],gradient=c['gradient_norm'],
                         min_freq=c['frequencies_cm1'][0],coord_bohr=coord('SiH2O',np.array(c['geometry_bohr']))))
    with (out/'IM01W_SiH2O_profile_REVIEW.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)
    result=dict(ends=ends,edges=b['edges'],alerts=[v for t in b['branches'] for v in t['warnings'] if v.get('warning')])
    q=raw/'SiH2O_review'
    if (q/'probe.json').exists():
        v=read(q/'probe.json')
        if v['status']!='partial':
            assert pid==v['pid'] and len(v['probes'])==2
            result.update(full=v,review_Eg=records(q,590,pid,1e-11))
            for z in v['probes']:
                U=np.array(z['U'])
                assert U.shape==(12,5) and np.linalg.norm(U.T@U-np.eye(5))<1.e-9
                assert np.linalg.norm(U.T@z['g'])<1.e-9
                mats=z['matrices'];u,w=[np.array(m['B']) for m in mats]
                delta=np.linalg.norm(u-w,2)
                assert (max(np.linalg.eigvalsh(A)[0] for A in [u,w])+max(1e-6,2*delta)<0)==z['alert']
    return result
if __name__=='__main__':print(veto()['ends'])
