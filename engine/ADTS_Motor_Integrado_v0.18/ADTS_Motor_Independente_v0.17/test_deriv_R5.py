import numpy as np,json,time
from engine_r5 import scf
from derivatives_r5 import gradient
from pathlib import Path
res={};grid=(24,10,20);H=np.array([[0.,0,0],[0,0,1.4]]);W=np.array([[0.,0,0],[1.43,0,1.1],[-1.43,0,1.1]]);els=['O','H','H']
def save(k,v):
 res[k]=v;Path('deriv_R5.json').write_text(json.dumps(res,indent=2));print(k,v,flush=True)
def finite(f,x,h=.001):
 return np.array([(f(x+v.reshape(x.shape))-f(x-v.reshape(x.shape)))/(2*h) for v in np.eye(x.size)*h]).reshape(x.shape)
for label,e,x,me,ba in [('H2',['H','H'],H,'pbe0','sto-3g'),('H2O',els,W,'pbe0','sto-3g'),('H2_p',['H','H'],H,'pbe','6-31g(d,p)-6d')]:
 t=time.time();print('start',label,flush=True);out,g=gradient(e,x,name=ba,method=me,grid=grid);print('analytic',g,flush=True);fd=finite(lambda y:scf(e,y,name=ba,method=me,grid=grid,screen=0.)['E'],x);save('grad_'+label,dict(E=out['E'],maxerr=float(np.max(abs(g-fd))),translation=float(np.linalg.norm(g.sum(axis=0))),analytic=g.tolist(),fd=fd.tolist(),seconds=time.time()-t))
for n in [50,100]:
 out,g=gradient(['H','H'],H,method='pbe0',grid=grid,dielectric=78.4,surface_n=n);fd=finite(lambda y:scf(['H','H'],y,method='pbe0',grid=grid,screen=0.,dielectric=78.4,surface_n=n)['E'],H);save('solv_grad_'+str(n),dict(E=out['E'],polar=out['solvation_electrostatic'],maxerr=float(np.max(abs(g-fd))),gradient=g.tolist(),translation=float(np.linalg.norm(g.sum(axis=0)))))
