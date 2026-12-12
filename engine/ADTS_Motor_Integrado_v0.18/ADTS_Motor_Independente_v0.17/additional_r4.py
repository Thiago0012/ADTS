import json,time,numpy as np
from pathlib import Path
from semiempirical_r4 import scf_valence
from engine import scf
from engine_r4 import scf as newscf
from gp_reference import GP
from r2_reference import energy
from scipy.linalg import eigh
from scipy.sparse.linalg import LinearOperator,eigsh
from stability_r4 import orbital_hessian
out={}
def save(k,v):
 out[k]=v;Path('additional_R4.json').write_text(json.dumps(out,indent=2));print(k,str(v)[:1500],flush=True)
# Fixed train/test division before predictions. No experimental fitting.
lo=lambda r:scf_valence(['H','H'],[[0.,0,0],[0,0,r]])['E']
hi=lambda r:energy([[0.,0,0],[0,0,r]],1,1,'cc-pvdz')
X=np.array([1.,1.5,2.,2.5,3.,4.]);T=np.array([1.125,1.25,1.375,1.625,1.75,1.875,2.125,2.25,2.375,2.625,2.75,2.875,3.125,3.25,3.5,3.75]);dh=.001
E=np.array([hi(r) for r in X]);G=np.array([(hi(r+dh)-hi(r-dh))/(2*dh) for r in X]);L=np.array([lo(r) for r in X]);LG=np.array([(lo(r+dh)-lo(r-dh))/(2*dh) for r in X]);models={'direct':GP(X[:,None],E,G[:,None]),'delta':GP(X[:,None],E-L,(G-LG)[:,None])};Et=np.array([hi(r) for r in T]);Gt=np.array([(hi(r+dh)-hi(r-dh))/(2*dh) for r in T]);Lt=np.array([lo(r) for r in T]);LGt=np.array([(lo(r+dh)-lo(r-dh))/(2*dh) for r in T]);m={}
for k,gp in models.items():
 pred=np.array([gp.predict([r]) for r in T]);p=pred[:,0]+(Lt if k=='delta' else 0.);g=pred[:,1]+(LGt if k=='delta' else 0.);m[k]=dict(mae_kcal=float(np.mean(abs(p-Et))*627.509474),max_kcal=float(np.max(abs(p-Et))*627.509474),grad_rmse=float(np.sqrt(np.mean((g-Gt)**2))),pred=p.tolist(),gradient=g.tolist())
save('delta_h2',dict(train=X.tolist(),test=T.tolist(),reference=Et.tolist(),reference_gradient=Gt.tolist(),models=m,training_high_evaluations=18,test_high_evaluations=48,model='FCI/cc-pVDZ'))
# Scaling on separated dimers, no claim of general reactive performance.
rows=[]
for n in (10,40,100,200):
 x=np.array([[i*10.,0,z] for i in range(n//2) for z in (0.,1.4)]);t=time.perf_counter()
 try:
  a=scf_valence(['H']*n,x);rows.append(dict(atoms=n,seconds=time.perf_counter()-t,E=a['E'],iterations=a['iterations'],orbitals=a['norb'],charge_sum=sum(a['charges'])))
 except Exception as e:rows.append(dict(atoms=n,error=str(e)))
 save('scaling',rows)
# Same molecular geometry, old/new field comparison.
for name,el,x,c in [('water',['O','H','H'],np.array([[0,0,0],[1.43233673,0,1.10715266],[-1.43233673,0,1.10715266]]),0),('OH-',['O','H'],np.array([[0,0,0],[0,0,1.83]]),-1)]:
 gas=scf(el,x,c)['E'];rows=[]
 for n in (100,200,400):
  a=scf(el,x,c,dielectric=78.4,surface_n=n);rows.append(dict(n=n,legacy=(a['E']-gas)*627.509474))
 save('legacy_'+name,rows)
 # final higher grid test for ion, neutral
 n=600 if len(x)==3 else 800;a=newscf(el,x,c,dielectric=78.4,surface_n=n);save('higher_'+name,dict(n=n,delta=(a['E']-gas)*627.509474))
# Regression equivalence of new engine for gas calculations.
water=np.array([[0,0,0],[1.43233673,0,1.10715266],[-1.43233673,0,1.10715266]])
rows=[]
for method in ('hf','mp2','lda','pbe'):
 a=scf(['O','H','H'],water,method=method);b=newscf(['O','H','H'],water,method=method);rows.append(dict(method=method,delta=b['E']-a['E']));assert abs(b['E']-a['E'])<1e-10
save('gas_regression',rows)
