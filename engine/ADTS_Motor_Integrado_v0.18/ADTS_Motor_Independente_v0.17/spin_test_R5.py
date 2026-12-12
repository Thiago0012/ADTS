import numpy as np,json
from engine_r5 import scf
from stability_r5 import lowest,spin_lowest
from scipy.linalg import expm
from scipy.optimize import minimize_scalar
R={};grid=(30,12,24);K=627.509474
def save(k,v):R[k]=v;open('spin_R5.json','w').write(json.dumps(R,indent=2));print(k,v,flush=True)
for method in ['pbe','pbe0','lc-lda-pbec']:
 x=np.array([[0.,0,0],[0,0,1.4]]);r=scf(['H','H'],x,method=method,grid=grid);u=scf(['H','H'],x,method=method,grid=grid,unrestricted=True);save('restricted_limit_'+method,dict(restricted=r['E'],unrestricted=u['E'],delta=u['E']-r['E']))
for r in [1.4,3.,5.]:
 x=np.array([[0.,0,0],[0,0,r]]);o,d=scf(['H','H'],x,method='pbe0',grid=grid,unrestricted=True,details=True);v=spin_lowest(o,d);C=d['C'];n=o['na'];w=np.array(v['mode']);
 # independent finite-difference energy curvature at fixed orbitals
 def energy(t):
  pp=[]
  for c,b in zip(C,w):
   Q=np.array([[0,-b],[b,0]]);c1=c@expm(t*Q);pp.append(c1[:,:1]@c1[:,:1].T)
  P=np.array(pp);D=P.sum(axis=0);J=np.einsum('pqrs,rs->pq',d['g'],D);Kx=np.einsum('prqs,ars->apq',d['g'],P);return np.sum(D*d['h'])+.5*np.sum(D*J)-.125*np.sum(P*Kx)+d['xc'].compute(P)[0]+d['En']
 h=.001;fd=(energy(h)-2*energy(0)+energy(-h))/h**2;v.update(E=o['E'],fd=float(fd),delta=float(fd-v['curvature']));
 if v['status']=='unstable':
  pp=[]
  for c,b in zip(C,w):
   c1=c@expm(.3*np.array([[0,-b],[b,0]]));pp.append(c1[:,:1]@c1[:,:1].T)
  try:
   alt=scf(['H','H'],x,method='pbe0',grid=grid,unrestricted=True,initial_density=pp);v.update(alt_E=alt['E'],alt_S2=alt['S2'])
  except Exception as e:v['alt_error']=str(e)
 save('stability_'+str(r),v)
# open-shell H+H2, symmetry-constrained stationary reference search (not a full TS search)
for ba in ['sto-3g','6-31g(d,p)-6d']:
 for me in ['pbe','pbe0','lc-lda-pbec']:
  try:
   cfg=dict(name=ba,method=me,grid=grid,unrestricted=True);ea=scf(['H'],[[0.,0,0]],mult=2,**cfg)['E'];f=lambda r:scf(['H','H'],[[0.,0,0],[0,0,r]],**cfg)['E'];m=minimize_scalar(f,bounds=(1.15,1.65),method='bounded',options={'xatol':2e-5});r=m.x;h=.003;curv=(f(r+h)-2*f(r)+f(r-h))/h**2;g=lambda t:scf(['H']*3,[[0,0,-t],[0,0,0],[0,0,t]],mult=2,**cfg)['E'];ts=minimize_scalar(g,bounds=(1.45,2.2),method='bounded',options={'xatol':2e-5});save(ba+'_'+me,dict(E_H=ea,E_H2=m.fun,E_H3=ts.fun,r_H2=r,frequency_harmonic=float(np.sqrt(curv/(1.007825/2))*5140.487),r_H3=ts.x,barrier=(ts.fun-ea-m.fun)*K,success=bool(m.success and ts.success)))
  except Exception as e:save(ba+'_'+me,dict(error=str(e)))
