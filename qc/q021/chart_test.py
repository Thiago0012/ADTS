from common import *
from internal_chart import Internal
from optts_metric_r314 import unit
a=read(raw/'G3/diagnosis.json')
x=np.array(a['x']);Q=np.array(a['Q']);e=['Si']+['O','H']*4
c=Internal(x,Q,e)
g=np.array(a['g']);B=np.array(a['B']);zero=np.zeros(21)
K=c.connection(zero,g)
rng=np.random.default_rng(3140210)
O=np.linalg.qr(rng.normal(size=(3,3)))[0]
O[:,0]*=np.linalg.det(O)
U=np.linalg.qr(rng.normal(size=(21,21)))[0]
j=rng.permutation(9)
P=(Q@U).reshape(9,3,21)[j].transpose(0,2,1)@O
u=Internal(x[j]@O+1.,P.transpose(0,2,1).reshape(Q.shape),[e[i] for i in j])
rows=[]
for p in [np.array(a['p']),*(.08*unit(y) for y in rng.normal(size=(6,21)))]:
    q,A,d=c.invert(p)
    ref=U@u.invert(U.T@p)[0]
    f=lambda q:c.evaluate(q)[1].T@(g+B@c.evaluate(q)[0])
    eps=[]
    for h in [2.e-5,1.e-5]:
        v=unit(p)
        lam=np.linalg.solve(A.T,f(q))
        exact=(A.T@B@A+c.connection(q,lam))@v
        approx=(f(q+h*v)-f(q-h*v))/(2*h)
        eps.append(norm(exact-approx)/norm(exact))
    bonds=[i for i,l in enumerate(c.labels) if l[0]=='bond']
    stiff=lambda y:norm((c.evaluate(y)[2]-c.J@p)[bonds])
    rows.append(dict(**d,fd=eps,covariance=norm(q-ref),bond_drift_linear=stiff(p),bond_drift_internal=stiff(q)))
    assert norm(q-ref)<1e-10 and max(eps)<1e-6 and stiff(q)<1e-11
print(c.rank,norm(K),np.linalg.eigvalsh(B-K)[:5],rows[0]['bond_drift_linear'],rows[0]['bond_drift_internal'])
save_json(raw/'G3/chart_test.json',dict(tests=rows,rank=c.rank,connection=K,corrected=B-K))
