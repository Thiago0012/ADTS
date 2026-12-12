import numpy as np,json,time
from engine_r5 import scf
from derivatives_r5 import gradient
from solvent_gradient_r5 import area
from smooth_solvent_r4 import unit_surface
from scipy.special import erf
from solvent import matrix
K=627.509474;res={};grid=(24,10,20)
def save(k,v):
 res[k]=v;open('solvent_R5.json','w').write(json.dumps(res,indent=2));print(k,v,flush=True)
def fd(f,x,h=.001):return np.array([(f(x+v.reshape(x.shape))-f(x-v.reshape(x.shape)))/(2*h) for v in np.eye(x.size)*h]).reshape(x.shape)
for el,x,q in [(['H','H'],np.array([[0.,0,0],[0,0,1.4]]),0),(['O','H','H'],np.array([[0.,0,0],[1.43,0,1.1],[-1.43,0,1.1]]),0),(['O','H'],np.array([[0.,0,0],[0,0,1.85]]),-1)]:
 for n in [100,200,400]:
  try:
   t=time.time();o,g=gradient(el,x,q,method='pbe0',grid=grid,dielectric=78.4,surface_n=n);row=dict(E=o['E'],polar=o['solvation_electrostatic'],gradient=g.tolist(),translation=float(np.linalg.norm(g.sum(axis=0))),seconds=time.time()-t)
   if n==100:
    f=fd(lambda y:scf(el,y,q,method='pbe0',grid=grid,screen=0.,dielectric=78.4,surface_n=n)['E'],x);row['fd_maxerr']=float(np.max(abs(f-g)));row['fd_gradient']=f.tolist();S,gs=area(el,x,n);row['area']=S;row['area_grad_error']=float(np.max(abs(gs-fd(lambda y:area(el,y,n)[0],x))))
   save(''.join(el)+'_'+str(q)+'_'+str(n),row)
  except Exception as e:save(''.join(el)+'_'+str(q)+'_'+str(n),dict(error=str(e)))
# dielectric contrast independent benchmark: exact dielectric sphere vs scaled conductor.
R=3.;a=.9;n=400;u,s,shift=unit_surface(n);p=R*u;s=R*s;A=matrix(p,s)+np.eye(n)*shift/R;rr=np.linalg.norm(p-[0,0,a],axis=1);V=erf(rr/(np.sqrt(2)*s))/rr
for ep in [2.,4.,20.,78.4]:
 f=1-1/ep;val=-.5*f*V@np.linalg.solve(A,V);l=np.arange(100);ref=-.5/R*np.sum((ep-1)*(l+1)/(l+ep*(l+1))*(a/R)**(2*l));save('sphere_eps_'+str(ep),dict(value=float(val),exact=float(ref),error_percent=float(abs(val-ref)/abs(ref)*100)))
