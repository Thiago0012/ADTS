import json,time,sys,numpy as np
from scipy.optimize import minimize
from scipy.linalg import null_space
from scipy.spatial.transform import Rotation
from engine import scf,Oracle,integrals
from saddle_reference import Oracle as SaddleOracle,refine
from lda import xc
from pathlib import Path
out={}
def save():Path('polar.json').write_text(json.dumps(out,indent=2))
# inversion, predefined symmetry chart; 2D search, full vibrational verification separately
el=['N','H','H','H'];ang=np.arange(3)*2*np.pi/3;D=np.stack([np.cos(ang),np.sin(ang),0*ang],axis=1)
def geom(q):return np.vstack([[0,0,q[1]],q[0]*D])
for ba,me in [('6-31g(d,p)-6d','hf'),('6-31g(d,p)-6d','mp2'),('6-31g(d,p)-6d','pbe')]:
 t=time.time();ora=Oracle(el,name=ba,method=me,budget=2500,grid=(45,14,28));E=lambda q:ora.energy(geom(q));
 def gq(q,h=.002):return np.array([(E(q+d)-E(q-d))/(2*h) for d in np.eye(2)*h])
 def Hq(q,h=.003):return np.column_stack([(gq(q+d)-gq(q-d))/(2*h) for d in np.eye(2)*h])
 m=minimize(E,[1.8,.7],jac=gq,method='BFGS',options={'gtol':3e-7,'maxiter':80});q=m.x;seed=q*np.array([1.,0.])+[.03,.06];result=refine(SaddleOracle(gq,Hq),seed,rho=.15,maxiter=35,gtol=4e-7,ctol=1e-5,maxdist=.7);ts=np.array(result['x']);barrier=(E(ts)-E(q))*627.509474
 row=dict(min=q.tolist(),min_grad=float(np.linalg.norm(gq(q))),ts=ts.tolist(),seed=seed.tolist(),barrier=barrier,E_min=E(q),E_ts=E(ts),result=result,search_calls=ora.calls,seconds=time.time()-t)
 if False:
  x=geom(ts);mass=np.array([14.003074,1.007825,1.007825,1.007825]);center=np.average(x,axis=0,weights=mass);rig=np.column_stack([np.tile(v,(4,1)).ravel() for v in np.eye(3)]+[np.cross(np.tile(v,(4,1)),x-center).ravel() for v in np.eye(3)]);sqrtm=np.repeat(np.sqrt(mass),3);U=null_space((sqrtm[:,None]*rig).T);B=U/sqrtm[:,None];h=.005;zero=np.zeros(6);f=lambda q:ora.energy(x+(B@q).reshape(4,3));H=np.zeros((6,6));I=np.eye(6)*h;e0=f(zero)
  for i in range(6):
   H[i,i]=(f(I[i])-2*e0+f(-I[i]))/h**2
   for j in range(i):H[i,j]=H[j,i]=(f(I[i]+I[j])-f(I[i]-I[j])-f(-I[i]+I[j])+f(-I[i]-I[j]))/(4*h*h)
  eig=np.linalg.eigvalsh(H);row.update(full_gradient=float(np.linalg.norm(ora.gradient(x))),vib_eigs=eig.tolist(),freq=(np.sign(eig)*np.sqrt(abs(eig))*5140.487).tolist(),index=int(sum(eig< -1e-6)),total_calls=ora.calls)
 out[ba+'_'+me]=row;save();print(ba,me,'barrier',barrier,'status',result['status'],'q',q,'ts',ts,'freq',row.get('freq'),'calls',ora.calls,flush=True)
