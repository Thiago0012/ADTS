import numpy as np
from core import orthogonalizer
from solv import response,blend
rng=np.random.default_rng(315)
for n in (3,12,40):
    U,_=np.linalg.qr(rng.normal(size=(n,n)))
    S=(U*np.geomspace(.01,2,n))@U.T
    X,m=orthogonalizer(S); assert m['metric_error']<1e-10
try: orthogonalizer(np.diag([1.,1e-14])); raise AssertionError('rank accepted')
except ValueError: pass
B=rng.normal(size=(8,8)); A=B.T@B+np.eye(8); v=rng.normal(size=8)
D=rng.normal(size=(8,8)); D=(D+D.T)/2; b=rng.normal(size=8)
for f in (0.,.5,1-1/78.4):
    E,g,q=response(A,v,D[None],b[None],f)
    h=1e-5
    ep=response(A+h*D,v+h*b,D[None],b[None],f)[0]; em=response(A-h*D,v-h*b,D[None],b[None],f)[0]
    assert abs((ep-em)/(2*h)-g[0])<1e-8
E,g=blend([2.,3.],[[1.],[4.]],[.4,.6],[[.2],[-.2]])
assert abs(E-2.6)<1e-12 and abs(g[0]-2.6)<1e-12
print('PASS: 3 overlap matrices, rank rejection, 3 reaction-field derivative cases, blend')
