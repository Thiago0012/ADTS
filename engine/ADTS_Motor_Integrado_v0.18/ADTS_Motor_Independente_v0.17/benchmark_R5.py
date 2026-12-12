import numpy as np,json,time
from engine_r5 import scf
from derivatives_r5 import gradient
from dispersion_r5 import d2
from saddle_reference import Oracle,refine
from scipy.optimize import minimize
from adts_el import vib_basis
K=627.509474;B=.529177210903;res={};grid=(30,12,24)
def save(k,v):res[k]=v;open('bench_R5.json','w').write(json.dumps(res,indent=2));print(k,v,flush=True)
# dispersion S22 frozen geometries; no counterpoise available, flag BSSE
els=['O','H','H','O','H','H'];x=np.array([[-1.551007,-.114520,0],[-1.934259,.762503,0],[-.599677,.040712,0],[1.350625,.111469,0],[1.680398,-.373741,-.758561],[1.680398,-.373741,.758561]])/B
for basis in ['sto-3g','6-31g']:
 for me in ['pbe','pbe0']:
  try:
   cfg=dict(name=basis,method=me,grid=grid);a=scf(els[:3],x[:3],**cfg)['E'];b=scf(els[3:],x[3:],**cfg)['E'];c=scf(els,x,**cfg)['E'];v=(c-a-b)*K;cor=(d2(els,x,.75)[0]-d2(els[:3],x[:3],.75)[0]-d2(els[3:],x[3:],.75)[0])*K
   save('water_dimer_'+basis+'_'+me,dict(E_interaction=v,d2_at_s6_075=cor,corrected=v+cor,reference=-.2177*23.0605478,BSSE_corrected=False,geometry_source='S22 ASE data',PBE0_scale_sensitivity_not_fitted=True))
  except Exception as e:save('water_dimer_'+basis+'_'+me,dict(error=str(e)))
# analytic d basis test direction on water, compare FD; don't imply all molecules tested
try:
 W=np.array([[0.,0,0],[1.43,0,1.1],[-1.43,0,1.1]]);t=time.time();o,g=gradient(els[:3],W,name='6-31g(d,p)-6d',method='pbe0',grid=grid);v=np.random.default_rng(5).normal(size=W.shape);v/=np.linalg.norm(v);h=.001;fd=(scf(els[:3],W+h*v,name='6-31g(d,p)-6d',method='pbe0',grid=grid,screen=0.)['E']-scf(els[:3],W-h*v,name='6-31g(d,p)-6d',method='pbe0',grid=grid,screen=0.)['E'])/(2*h);save('gradient_d_direction',dict(analytic=float(np.sum(g*v)),fd=fd,error=float(abs(np.sum(g*v)-fd)),translation=float(np.linalg.norm(g.sum(axis=0))),seconds=time.time()-t))
except Exception as e:save('gradient_d_direction',dict(error=str(e)))
# NH3 PBE0/STO-3G two-dimensional chart, use old refiner with new analytic gradient
el=['N','H','H','H'];ang=np.arange(3)*2*np.pi/3;D=np.stack([np.cos(ang),np.sin(ang),0*ang],axis=1);J=np.column_stack([np.vstack([[0,0,0],D]).ravel(),np.vstack([[0,0,1],np.zeros((3,3))]).ravel()]);geom=lambda q:(J@np.asarray(q)).reshape(4,3);calls=0;cache={}
def eg(q):
 global calls
 k=np.asarray(q).tobytes()
 if k not in cache:
  if calls>=100:raise RuntimeError('SCF budget exhausted')
  calls+=1;o,g=gradient(el,geom(q),method='pbe0',grid=grid);cache[k]=(o['E'],J.T@g.ravel())
 return cache[k]
try:
 t=time.time();m=minimize(lambda q:eg(q)[0],[1.8,.7],jac=lambda q:eg(q)[1],method='BFGS',options={'gtol':1e-6,'maxiter':30});H=lambda q:np.column_stack([(eg(q+v)[1]-eg(q-v)[1])/.006 for v in np.eye(2)*.003]);r=refine(Oracle(lambda q:eg(q)[1],H),np.array([m.x[0]+.04,.08]),rho=.15,maxiter=12,gtol=1e-6,ctol=1e-5,maxdist=.7);q=np.array(r['x']);x=geom(q);o,g=gradient(el,x,method='pbe0',grid=grid);Bv=vib_basis(el,x);G=lambda y:gradient(el,y.reshape(x.shape),method='pbe0',grid=grid)[1].ravel();HH=np.column_stack([Bv.T@(G(x.ravel()+.003*v)-G(x.ravel()-.003*v))/.006 for v in Bv.T]);w=np.linalg.eigvalsh((HH+HH.T)/2);save('NH3_refine',dict(min=m.x.tolist(),min_success=bool(m.success),ts=q.tolist(),status=r['status'],barrier=(o['E']-m.fun)*K,gradient_norm=float(np.linalg.norm(g)),vib_eigs=w.tolist(),frequencies=(np.sign(w)*np.sqrt(abs(w))*5140.487).tolist(),calls_reduced=calls,full_validation_scf=1+2*len(w),seconds=time.time()-t))
except Exception as e:save('NH3_refine',dict(error=str(e),calls=calls))
# compute PBE0 polarized NH3 difference in known R3 geometries, not optimized PBE0
try:
 p=json.load(open('polar.json'))['6-31g(d,p)-6d_hf'];cfg=dict(name='6-31g(d,p)-6d',method='pbe0',grid=grid);a=scf(el,geom(p['min']),**cfg)['E'];b=scf(el,geom(p['ts']),**cfg)['E'];save('NH3_polarized_fixed',dict(delta=(b-a)*K,geometries='HF R3 min and TS',stationary_at_PBE0=False))
except Exception as e:save('NH3_polarized_fixed',dict(error=str(e)))
