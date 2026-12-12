import numpy as np,json,time,traceback
from pathlib import Path
from engine_r4 import scf
from state_tools_r4 import lowest,continuity
from stability_r4 import orbital_hessian
from solvent_derivative_r4 import gradient_audit
from semiempirical_r4 import scf_valence
from gp_reference import GP
out=json.loads(Path('partial_tests_R4.json').read_text())
def test(k,f):
 try:t=time.perf_counter();out[k]=dict(result=f(),seconds=time.perf_counter()-t)
 except Exception as e:out[k]=dict(error=str(e),traceback=traceback.format_exc())
 Path('final_tests_R4.json').write_text(json.dumps(out,indent=2));print(k,str(out[k])[:1800],flush=True)
water=np.array([[0,0,0],[1.43233673,0,1.10715266],[-1.43233673,0,1.10715266]])
def stability_compare():
 rows=[]
 for el,x,name in [(['H','H'],[[0,0,0],[0,0,3.]],'sto-3g'),(['O','H','H'],water,'6-31g')]:
  a,d=scf(el,x,name=name,details=True);h,_,_=orbital_hessian(a,d);v=np.linalg.eigvalsh(h)[0];r=lowest(a,d);b,db=scf(el,x,name=name,details=True,eri='chol');s=lowest(b,db);rows.append(dict(basis=name,explicit=float(v),dense=r,chol=s,dense_error=abs(r['min_curvature']-v),chol_error=abs(s['min_curvature']-v)))
 return rows
# preserved from partial run
def tracking():
 x=np.array([[0.,0,0],[0,0,1.4]]);y=x.copy();y[1,2]=1.41;a,d=scf(['H','H'],x,details=True);b,e=scf(['H','H'],y,details=True);return dict(same=continuity(['H','H'],x,x,a,d,a,d),step=continuity(['H','H'],x,y,a,d,b,e))
# preserved from partial run
test('solvent_gradient_H2',lambda:gradient_audit(['H','H'],[[0,0,0],[0,0,1.4]],grids=(24,50)))
# Higher-grid water/OH gradient audit timed out; no result claimed.
# Test a multielement reaction chart, fixed N-H arrangement radius; no claim of optimized barrier.
from math import pi
X=np.array([-.95,-.65,-.3,.3,.65,.95]);T=np.array([-.8,-.475,-.15,0.,.15,.475,.8]);h=.002
els=['N','H','H','H'];def_dummy=0

def xyz(q):return np.vstack([[0.,0,q],[[1.82*np.cos(t),1.82*np.sin(t),0.] for t in np.arange(3)*2*pi/3]])
def nh3():
 lo=lambda q:scf_valence(els,xyz(q))['E'];hi=lambda q:scf(els,xyz(q),method='hf')['E'];E=np.array([hi(q) for q in X]);L=np.array([lo(q) for q in X]);G=np.array([(hi(q+h)-hi(q-h))/(2*h) for q in X]);LG=np.array([(lo(q+h)-lo(q-h))/(2*h) for q in X]);Et=np.array([hi(q) for q in T]);Gt=np.array([(hi(q+h)-hi(q-h))/(2*h) for q in T]);Lt=np.array([lo(q) for q in T]);LGt=np.array([(lo(q+h)-lo(q-h))/(2*h) for q in T]);m={}
 for k,gp in [('direct',GP(X[:,None],E,G[:,None])),('delta',GP(X[:,None],E-L,(G-LG)[:,None]))]:
  p=np.array([gp.predict([q]) for q in T]);ep=p[:,0]+(Lt if k=='delta' else 0.);g=p[:,1]+(LGt if k=='delta' else 0.);m[k]=dict(mae_kcal=float(np.mean(abs(ep-Et))*627.509474),max_kcal=float(np.max(abs(ep-Et))*627.509474),grad_rmse=float(np.sqrt(np.mean((g-Gt)**2))),predictions=ep.tolist())
 return dict(train=X.tolist(),test=T.tolist(),reference=Et.tolist(),models=m,training_high_evaluations=18,test_high_evaluations=21)
test('delta_nh3',nh3)
