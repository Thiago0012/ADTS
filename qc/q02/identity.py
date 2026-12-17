from campaign import *
from freq_r314 import spectrum_ok
from integrated_r314 import save_json
from numpy.linalg import norm
def result(p):return read(p/'run.adts/run.results/r314/result.json')
def align(x,y,m):
    x=x-np.average(x,axis=0,weights=m);y=y-np.average(y,axis=0,weights=m)
    u,_,v=np.linalg.svd((x*m[:,None]).T@y)
    R=u@np.diag([1,1,np.linalg.det(u@v)])@v
    return norm((x@R-y)*np.sqrt(m[:,None])),R
def height(x):
    n=np.cross(x[2]-x[1],x[3]-x[1])
    return (x[0]-x[1:].mean(axis=0))@(n/norm(n))
def match(a,b):
    x=np.array(a['geometry_bohr']);y=np.array(b['geometry_bohr'])
    m=np.array(b['masses_u']);d,R=align(x,y,m)
    v=np.array(a['unstable_mode'])@R;u=np.array(b['unstable_mode'])
    overlap=abs(np.sum(m[:,None]*u*v))
    df=abs(np.array(a['frequencies_cm1'])-b['frequencies_cm1'])
    de=abs(a['E']-b['E'])
    angle=np.cross(x[2]-x[1],x[3]-x[1]);angle/=norm(angle)
    amp=abs((np.array(a['unstable_mode'])[0]-np.mean(a['unstable_mode'][1:],axis=0))@angle)
    ok=(spectrum_ok(a) and a['index']==1 and a['gradient_norm']<=1e-5 and d<=.002 and de<=1e-6 and overlap>=.99
        and np.all(df<=np.maximum(1,.001*abs(np.array(b['frequencies_cm1'])))))
    return dict(passed=bool(ok),distance=d,dE=de,mode_overlap=overlap,inversion=amp,max_dcm=max(df),height=height(x))
if __name__=='__main__':
    rows={}
    for p in [raw/'G0/freq',*sorted((raw/'G1').glob('*'))]:
        if (p/'run.adts/run.summary.json').exists():
            r=result(p)
            c=r['certificate']
            rows[p.name]=match(c,cert('TS')) if c and c.get('index')==1 else r['status']
    c=read(raw/'ref/R22mix/data.json')['certificate']
    rows['R22mix']=match(c,cert('TS'))
    print({k:round(v['distance'],8) if isinstance(v,dict) and v['passed'] else v for k,v in rows.items()})
    save_json(raw/'G1/match.json',rows)
