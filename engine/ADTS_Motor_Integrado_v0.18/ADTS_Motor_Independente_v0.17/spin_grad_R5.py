import numpy as np,json,time
from derivatives_r5 import gradient
from engine_r5 import scf
from adts_el import vib_basis
from scipy.optimize import minimize_scalar
K=627.509474;res={};grid=(24,10,20)
def save(k,v):res[k]=v;open('spin_grad_R5.json','w').write(json.dumps(res,indent=2));print(k,v,flush=True)
for method,els,x,q,m in [('pbe0',['O','H'],np.array([[0.,0,0],[0,0,1.85]]),0,2),('lc-lda-pbec',['H','H'],np.array([[0.,0,0],[0,0,1.4]]),0,1),('pbe0',['H']*3,np.array([[0,0,-1.74],[0,0,0],[0,0,1.77]]),0,2)]:
 try:
  t=time.time();o,g=gradient(els,x,q,method=method,grid=grid,mult=m,unrestricted=True);fd=np.array([(scf(els,x+d.reshape(x.shape),q,m,method=method,grid=grid,unrestricted=True,screen=0.)['E']-scf(els,x-d.reshape(x.shape),q,m,method=method,grid=grid,unrestricted=True,screen=0.)['E'])/.002 for d in np.eye(x.size)*.001]).reshape(x.shape);save(method+'_'+''.join(els),dict(E=o['E'],maxerr=float(np.max(abs(g-fd))),translation=float(np.linalg.norm(g.sum(axis=0))),seconds=time.time()-t))
 except Exception as e:save(method+'_'+''.join(els),dict(error=str(e)))
# Independent PBEh fraction diagnostics, pre-specified 50% and 100% (no fitting)
for ax in [.5,1.]:
 try:
  cfg=dict(name='6-31g(d,p)-6d',method='pbe0',grid=(30,12,24),unrestricted=True,ax=ax);ea=scf(['H'],[[0,0,0]],mult=2,**cfg)['E'];f=lambda r:scf(['H','H'],[[0,0,0],[0,0,r]],**cfg)['E'];m=minimize_scalar(f,bounds=(1.15,1.65),method='bounded',options={'xatol':2e-5});r=m.x;h=.003;curv=(f(r+h)-2*f(r)+f(r-h))/h**2;g=lambda t:scf(['H']*3,[[0,0,-t],[0,0,0],[0,0,t]],mult=2,**cfg)['E'];ts=minimize_scalar(g,bounds=(1.45,2.2),method='bounded',options={'xatol':2e-5});save('PBEh_'+str(ax),dict(r_H2=r,frequency_harmonic=float(np.sqrt(curv/(1.007825/2))*5140.487),r_H3=ts.x,barrier=(ts.fun-ea-m.fun)*K,success=bool(m.success and ts.success)))
 except Exception as e:save('PBEh_'+str(ax),dict(error=str(e)))
# Full vibrational Hessian for standard PBE0 H3 at its constrained symmetric stationary geometry, using gradients.
try:
 r=json.load(open('spin_R5.json'))['sto-3g_pbe0']['r_H3'];x=np.array([[0.,0,-r],[0,0,0],[0,0,r]]);els=['H']*3;cfg=dict(method='pbe0',grid=(30,12,24),mult=2,unrestricted=True);o,g=gradient(els,x,**cfg);B=vib_basis(els,x);G=lambda y:gradient(els,y.reshape(x.shape),**cfg)[1].ravel();H=np.column_stack([B.T@(G(x.ravel()+.003*v)-G(x.ravel()-.003*v))/.006 for v in B.T]);w=np.linalg.eigvalsh((H+H.T)/2);save('H3_pbe0_full',dict(gradient_norm=float(np.linalg.norm(g)),vib_eigs=w.tolist(),freq=(np.sign(w)*np.sqrt(abs(w))*5140.487).tolist(),index=int(sum(w< -1e-6))))
except Exception as e:save('H3_pbe0_full',dict(error=str(e)))
