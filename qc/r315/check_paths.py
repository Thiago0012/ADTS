"""Re-audit raw certificates, path checkpoints and aligned spectral projectors."""
from points import *
from scipy.linalg import block_diag
sys.path.insert(0,str(root/'qc/im01'))
from evidence import validate,align,check,read,polyline_distance
suite=work/'suite'
im=Path(os.getenv('IM01_RAW','/workspace/IM01_lab/raw'))
gas=im/'audit/extended'
wat=Path(os.getenv('W_RAW','/workspace/W_lab/raw'))
def eig(a,b):
    x,y=[np.asarray(c['geometry_bohr']) for c in [a,b]]
    m=np.array(a['masses_u'])
    diff,T=align(x,y,m)
    f,h=[np.array(c['frequencies_cm1']) for c in [a,b]]
    assert a['index']==b['index'] and a['dimension']==b['dimension']
    M=np.repeat(np.sqrt(m),3)[:,None]
    A=block_diag(*([T.T]*len(m)))@(M*a['cartesian_modes'])
    B=M*b['cartesian_modes']
    clusters=[]
    for ids in np.split(np.arange(len(f)),np.where(np.minimum(np.diff(f),np.diff(h))>.05)[0]+1):
        u,v=A[:,ids],B[:,ids]
        clusters.append([ids.tolist(),float(norm(u@u.T-v@v.T,2))])
    return dict(geometry_mw=diff,dE=abs(a['E']-b['E']),dcm=max(abs(f-h)),clusters=clusters,
                max_projector_error=max(q for i,q in clusters),cm1=h,intervals=b['eigenvalue_intervals'])

def compare(name,sub,base,case):
    cache=suite/name/'checkpoint'
    p=suite/name/sub/'result.json'
    a=read(base/'result.json');b=read(p)
    summary,_=validate(case,cache,b)
    ts=eig(a['certificate'],b['certificate'])
    m=np.asarray(a['certificate']['masses_u'])
    _,R=align(np.array(a['x']),np.array(b['x']),m)
    def end(r,i):
        return r['audit']['endpoints'][i].get('linear',r['irc']['branches'][i]['endpoint'])
    shift=2*int(eig(end(a,1),end(b,1))['geometry_mw']>.002)
    ends=[];dist=[]
    for i in range(4):
        j=(i+shift)%4
        ends.append(eig(end(a,i),end(b,j)))
        L=a['irc']['branches'][i]['path'];P=b['irc']['branches'][j]['path']
        dist.append(polyline_distance([(np.array(v['q']).reshape(-1,3)@R).ravel() for v in L],[v['q'] for v in P]))
    mats=[ts,*ends]
    ok=max(dist)<=.005 and all(z['geometry_mw']<=.002 and z['dE']<=1e-8 and z['dcm']<=.05 for z in mats)
    print(case,'connected',ok,'dE,dcm,dproj,path',*[max(z[k] for z in mats) for k in ['dE','dcm','max_projector_error']],max(dist))
    return dict(summary=summary,TS=ts,endpoints=ends,paths=dist,swapped=bool(shift),
                baseline_sha256=hashlib.sha256((base/'result.json').read_bytes()).hexdigest(),
                status='PASS' if ok else 'INCONCLUSIVE')
def legacy():
    d=read(wat/'SiH2O_evd_path/result.json')
    assert d['status']=='transverse_review' and not d['irc']['edges'] and not d['connected']
    for t in d['irc']['branches']:
        check(wat/'SiH2O_evd_path/checkpoint',t['endpoint'],0,d['protocol'])
    p=read(wat/'SiH2O_review/probe.json')
    assert p['pid']==d['protocol']
    neg=[]
    for z in p['probes']:
        u,v=[np.array(t['B']) for t in z['matrices']]
        a=max(np.linalg.eigvalsh(mat)[0] for mat in [u,v])+max(1e-6,2*norm(u-v,2))
        assert a<0
        neg.append(a)
    c=read(im/'bridge/SiOH4_center/data.json')['result']['certificate']
    assert c['index']==1 and c['dimension']==21 and not c['unresolved']
    return dict(SiH2O_review_bounds=neg,SiOH4_cm1=c['frequencies_cm1'],SiOH4_IRC='absent',new=0)
if __name__=='__main__':
    record=dict(legacy=legacy(),jobs={},paths={})
    for name,sub,base,case in [('NH3','',gas/'NH3','NH3'),('HCN','',gas/'HCN','HCN'),
        ('peroxide','seed_00',gas/'network/seed_00','trans'),('peroxide','seed_01',gas/'network/seed_01','cis'),
        ('water','',wat/'NH3','NH3_aq'),('cis','',wat/'cis_evd','cis_aq')]:
        p=suite/name/'result.json'
        if not p.exists():continue
        d=read(p)
        record['jobs'][name]={k:d[k] for k in ['status','seconds','peak_KiB','accounting']}
        record['paths'][case]=compare(name,sub,base,case)
    dump(here/'results/CORE_PATHS.json',record)
