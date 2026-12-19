"""Out-of-sample guard tests. Does not alter frozen model parameters."""
from common import *
from freq_r314 import chart
from integrated_r314 import Session
from advanced import GeometryDomainRejected
from internal_chart import lift
from analytic import model
from generation import paths
from types import SimpleNamespace
def checks():
    x=np.array([[-1.,0.,0.],[0.,1e-7,0.],[1.,0.,0.]])
    m=np.ones(3)
    assert chart(x,m).geometry_status=='near_linear_ambiguous'
    def denied(x):raise AssertionError('unexpected E/g')
    s=Session(SimpleNamespace(pid='guard',eg=denied),m,budget=10)
    for y in (x,x[[0,0,1]]):
        try:s.eg(y)
        except GeometryDomainRejected as e:print('PASS refusal',e)
        else:raise AssertionError
    assert s.calls==0
    J=np.diag([1.,1.e-9])
    try:lift(J,np.ones(2),[('bond',),('bond',)])
    except ValueError as e:print('PASS ill-conditioned return',e)
    else:raise AssertionError
    H=np.diag([-1.,2.]);U=np.array([1.,0.])
    B,r,d=multisecant(H,[(U,H@U),(-U,H@U)])
    assert d>.04 and r==1
    print('PASS incompatible pair',d,r)
    for name in ['index2','soft','residual','alias']:
        o=Oracle(model(name,0.),76);log=[]
        try:
            a=local(o,np.zeros(2),log,prior=U)
            status=a['status']
        except BudgetExhausted:status='budget_exhausted'
        if name!='index2':assert status!='index1'
        else:assert {v['sign'] for v in log if v['action']=='transverse_child'}=={-1,1}
        print(name,status,o.calls)
        save_json(raw/('edge_'+name+'.json'),dict(log=log,status=status,calls=o.calls))
if __name__=='__main__':checks()
