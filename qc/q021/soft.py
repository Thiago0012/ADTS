"""Diagnostic only. Independent pairs, same native PES, no further search."""
from laboratory import *
from optts_metric_r314 import Wilson
from internal_chart import Internal
a=read(raw/'G3/C/data.json');z=np.array(a['x'])
H=np.array(read(raw/'G3/refresh.json')['B'])
def action(d,s,y):
    assert norm(y-z)<1e-13 and a['pid']==s.pid
    e,g=s.eg(z);Q=chart(z,s.m).Q
    w,V=np.linalg.eigh(H)
    phi=Internal(z,Q,s.native.els)
    K=phi.connection(np.zeros(len(w)),Q.T@g.ravel())
    d.update(probes=[],corrected=np.linalg.eigvalsh(H-K),observations=[])
    for i in (0,1):
        v=V[:,i];u=(Q@v).reshape(z.shape)
        r=phi.k*(phi.J@v)**2
        d['observations'].append(dict(mode=i,lam=w[i],projection=np.sum(g*u),
            torsion=sum(b for b,label in zip(r,phi.labels) if label[0] in ('cos','sin'))/sum(r),
            corrected_rayleigh=v@(H-K)@v))
        for h in (.003,.0015):
            f,G=s.eg(z+h*u);b,L=s.eg(z-h*u)
            hv=Q.T@(G-L).ravel()/(2*h)
            d['probes'].append(dict(mode=i,h=h,rayleigh=v@hv,ritz=norm(hv-w[i]*v),
                            scalar=((f-e)+(b-e))/h**2,slope_error=(f-b)/(2*h)-np.sum(g*u)))
    d.update(status='diagnostic_only')
run('G3/soft',(raw/'G3/refresh/job.inp').read_text(),Policy(radius=.08,min_pair_bohr=.35,maxiter=60),
    9,action,[raw/'G3/C/checkpoint',raw/'G3/refresh/checkpoint'])
