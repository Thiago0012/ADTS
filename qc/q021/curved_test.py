"""Independent analytic polynomial on the Si Wilson manifold, not an electronic run."""
from common import *
from internal_chart import Internal
from curved import arc
from optts_metric_r314 import search
from optts_r314 import ReducedOracle
a=read(raw/'G3/diagnosis.json');x=np.array(a['x']);Q=np.array(a['Q']);m=np.array(a['m'])
els=['Si']+['O','H']*4;phi=Internal(x,Q,els)
g=np.array(a['g']);H=np.array(a['B'])-phi.connection(np.zeros(21),g)
v=np.linalg.eigh(H)[1]
p=Policy(radius=.08,maxiter=60,min_pair_bohr=.35)
runs=[]
for span in (.12,.30):
    t=span*(.8*v[:,1]-.6*v[:,0])
    def eg(z):
        u,J,k,l=phi.graph.rows(z,np.eye(x.size))
        d=phi.L@(u-phi.z)-t
        return .5*d@H@d,(J.T@phi.L.T@H@d).reshape(x.shape)
    B=H+phi.connection(np.zeros(21),-H@t)
    def grad(q):return Q.T@eg(x+(Q@q).reshape(x.shape))[1].ravel()
    eps=2.e-5
    FD=np.column_stack([(grad(d)-grad(-d))/(2*eps) for d in eps*np.eye(21)])
    assert norm(FD-B)<1e-7
    for variant in ['A','AB','C']:
        d=dict(span=span,variant=variant,fd=norm(FD-B))
        o=Oracle(eg,83)
        if variant=='C':
            arc(o.eg,x,m,els,B,p,d,continuation=False)
            z=d['x']
        else:
            red=ReducedOracle(o,x,Q)
            r=search(red.eg,np.zeros(21),B,variant=variant,rows=lambda q:phi.graph.rows(red.unpack(q),Q),
                limit=lambda q,u:u*min(1.,.2/max(norm((Q@u).reshape(x.shape),axis=1).max(),1e-30)),
                domain=lambda u:norm(u)<=.60,gtol=p.gtol/(2*np.sqrt(max(m))))
            d.update(r)
            z=red.unpack(r['x'])
        d.update(final_gR=norm(eg(z)[1]),calls=o.calls,target_error=norm(phi.L@(phi.graph.rows(z,Q)[0]-phi.z)-t))
        print(span,variant,d['status'],o.calls,d['final_gR'],d['target_error'])
        if d['status']=='candidate':assert d['target_error']<.002 and d['final_gR']<1e-5
        runs.append(d)
save_json(raw/'G3/retraction_ablation.json',runs)
