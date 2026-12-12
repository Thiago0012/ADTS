import numpy as np,json,time
from scipy.optimize import root,minimize
from engine import Oracle
from gp_reference import GP
from saddle_reference import Oracle as SO,refine
from pathlib import Path
el=['N','H','H','H'];ang=np.arange(3)*2*np.pi/3;D=np.stack([np.cos(ang),np.sin(ang),0*ang],axis=1)
def geom(q):return np.vstack([[0,0,q[1]],q[0]*D])
o=Oracle(el,name='sto-3g',method='hf',budget=1000);E=lambda q:o.energy(geom(q))
def g(q,h=.002):return np.array([(E(q+d)-E(q-d))/(2*h) for d in np.eye(2)*h])
def H(q,h=.003):return np.column_stack([(g(q+d)-g(q-d))/(2*h) for d in np.eye(2)*h])
q=np.array(json.load(open('validation.json'))['sto-3g_hf']['min']);R=q;P=q*[1,-1];lo=np.array([1.55,-1.]);hi=np.array([2.15,1.]);pool=np.array([(a,b) for a in np.linspace(lo[0],hi[0],13) for b in np.linspace(lo[1],hi[1],17)]);mem=[]
def observe(x):mem.append((np.array(x),E(x),g(x)))
def model():X,e,G=map(np.array,zip(*mem));return GP(X,e,G,scales=((.35,.04),(1.3,.06)))
def candidates(m):
 pts=[]
 for x in pool[::5]:
  rr=root(m.g,x,jac=m.H,options={'maxfev':40});y=rr.x
  if np.all(y>lo) and np.all(y<hi) and np.linalg.norm(m.g(y))<1e-6 and np.linalg.eigvalsh(m.H(y))[0]<-1e-5 and np.linalg.eigvalsh(m.H(y))[1]>1e-5 and all(np.linalg.norm(y-z)>1e-3 for z in pts):pts.append(y)
 return pts
for x in [R,P,R*.75+P*.25,R*.25+P*.75,[1.65,-.4],[1.65,.4],[2.05,-.4],[2.05,.4]]:observe(x)
hist=[]
for k in range(6):
 m=model();pts=candidates(m);X=np.array([x[0] for x in mem]);avail=[x for x in pts if np.min(np.linalg.norm(X-x,axis=1))>.02];c=avail if avail and k%3!=2 else pool[np.min(np.linalg.norm(pool[:,None]-X[None,:],axis=2),axis=1)>.08];x=max(c,key=lambda y:m.std(y)[0]);pred=m.predict(x);observe(x);hist.append(dict(x=x.tolist(),energy_error=float(abs(pred[0]-mem[-1][1])),kind='saddle' if isinstance(c,list) else 'explore',n_saddles=len(pts)))
m=model();pts=candidates(m);out=dict(initial=8,adaptive=hist,model_saddles=[x.tolist() for x in pts],search_calls=o.calls,refinements=[])
for x in sorted(pts,key=lambda x:m.std(x)[0]):
 r=refine(SO(g,H),x,rho=.12,maxiter=30,gtol=4e-7,ctol=1e-5,maxdist=.6);out['refinements'].append(r)
 if r['status']=='saddle':
  y=np.array(r['x']);v=np.linalg.eigh(H(y))[1][:,0];ends=[]
  for sign in (-1,1):
   f=minimize(E,y+sign*.08*v,jac=g,method='BFGS',options={'gtol':4e-7,'maxiter':60});ends.append(dict(q=f.x.tolist(),gradient=float(np.linalg.norm(g(f.x))),min_eigs=np.linalg.eigvalsh(H(f.x)).tolist(),E=E(f.x)))
  out.update(saddle=y.tolist(),barrier=(E(y)-E(R))*627.509474,relaxed_ends=ends);break
out['calls']=o.calls;Path('adaptive_nh3.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
