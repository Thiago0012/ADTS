import bootstrap
import numpy as np,json
from search_r9 import rank_graph,chart,same
n=[dict(E=0.),dict(E=.002),dict(E=-.001),dict(E=.003)]
e=[dict(ends=[0,1],E=.012),dict(ends=[0,1],E=.017),dict(ends=[1,2],E=.013),dict(ends=[0,2],E=.020),dict(ends=[0,3],E=.010),dict(ends=[3,2],E=.011)]
r=rank_graph(n,e,0,2);assert len(r['paths'])==4 and abs(r['lowest']['max_TS_E']-.011)<1e-12 and abs(r['highest_sampled']['max_TS_E']-.020)<1e-12
assert rank_graph(n,e,0,2,1)['truncated'];assert rank_graph(n,[],0,2)['lowest'] is None
x=np.array([[0.,0,0],[1.5,0,0],[2.5,0,0]]);Q,V,s=chart(x,np.ones(3));assert Q.shape==(9,4)
x=np.array([[0.,0,0],[1.,0,0],[0.,1.,0],[0.,0.,1.]]);Q,V,s=chart(x,np.array([14.,1.,1.,1.]));assert Q.shape==(12,6);assert np.max(abs(Q.T@np.diag(s*s)@Q-np.eye(6)))<1e-12
print(json.dumps(dict(graph=r,linear_vibrations=4,nonlinear_vibrations=6,metric_error=float(np.max(abs(Q.T@np.diag(s*s)@Q-np.eye(6)))),tests='passed'),indent=2))
