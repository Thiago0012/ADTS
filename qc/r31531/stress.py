"""Secondary controls. Not pooled with the frozen sample.
The frozen quartic label includes a nonzero coupling k. Here k=0 at the minimum.
"""
from mathsuite import *
def run():
    rng=np.random.default_rng(819301)
    out=[]
    for n in (3,12):
        Q=np.linalg.qr(rng.normal(size=(n,n)))[0]
        for name in ['minimum','ring_minus','ring_plus','cluster','flat','roundoff','threshold']:
            u=np.zeros(n);v=Q[:,0]
            if name=='minimum':u[0]=1.
            if name.startswith('ring'):u[1]=.8 if name.endswith('plus') else -.8
            if name=='cluster':u[:2]=0.
            if name in ('threshold','roundoff'):u=rng.normal(size=n)*.015
            def fn(y):
                q=Q.T@y
                if name.startswith('ring') or name=='minimum':
                    f,g=model('ring' if name.startswith('ring') else 'quartic',0.)(q[:2])
                    return f+.25*q[2:]@q[2:],Q@np.r_[g,.5*q[2:]]
                if name=='cluster':
                    return np.sum((q[:2]**2-1)**2)+.25*q[2:]@q[2:],Q@np.r_[4*q[:2]*(q[:2]**2-1),q[2:]*.5]
                w=np.ones(n)*.5;w[0]=dict(flat=0.,roundoff=-.35,threshold=-8e-7)[name]
                # Smooth deterministic small-amplitude corrugation. No random oracle.
                amp=1.e-13 if name=='roundoff' else 0.
                f=.5*q@(w*q)+amp*np.sum(1-np.cos(1300*q))
                return f,Q@(w*q+amp*1300*np.sin(1300*q))
            for arm in ['Q02','AB','3153','full']:
                r=trial(fn,Q@u,v,None,name+'_'+str(n),arm)
                r['stationary']=(Q.T@r['y']).tolist()
                out.append(r)
    save_json(raw/'stress.json',out)
    table('stress.csv',[{k:v for k,v in a.items() if k not in ('x','y','log','stationary')} for a in out])
    for arm in ('Q02','AB','3153','full'):
        rows=[i for i in out if i['arm']==arm]
        print(arm,'correct',sum(a['success'] for a in rows),'false',sum(a['false'] for a in rows),
              [i['case'] for i in rows if not i['success']])
if __name__=='__main__':run()
