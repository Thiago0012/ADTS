import sys
from pathlib import Path
root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'engine/R12'),str(root/'research/im01')]
from implicit import *
from optts_r314 import Oracle
from irc_r314 import Settings
from scipy.integrate import solve_ivp
def test(stiff,level):
    cfg=Settings(max_step=.12/2**level,atol=2e-6/4**level,rtol=.002/2**level,gtol=1.e-5,kick=.015/2**level)
    # E = (1-x²)² + k/2 (y - .3 x²)²
    def eg(z):
        x,y=z;r=y-.3*x*x
        return (1-x*x)**2+.5*stiff*r*r,np.array([4*x*(x*x-1)-.6*x*stiff*r,stiff*r])
    h=np.diag([-4.,stiff])
    v=np.array([1.,0.]);a=np.array([0.,.6*stiff/(stiff+8.)])
    b=trace(Oracle(eg,2400),np.zeros(2),v,1,cfg,h,a)
    q=np.array([t['q'] for t in b['path']])
    ref=solve_ivp(lambda t,y:-eg(y)[1],(0,48),q[1],method='Radau',rtol=1.e-11,atol=1.e-13,max_step=.025)
    assert ref.success and norm(ref.y[:,-1]-[1.,.3])<1e-8
    err=polyline_distance(q,[q[0],*ref.y.T])
    print(stiff,level,b['status'],b['new_calls'],b['accepted'],err,q[-1])
    assert b['status']=='stationary_zone' and err<.005 and norm(q[-1]-[1.,.3])<1.e-4
    return q
if __name__=='__main__':
    for k in (.5,10.,1000.):
        q,r=(test(k,i) for i in range(2))
        assert polyline_distance(q,r)<.005
