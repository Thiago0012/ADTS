import numpy as np,json,time
from engine_r5 import scf,basis
from engine_r4 import scf as old
from gaussian_r5 import integrals_raw
from basis_data import Z
from xc_r5 import sr_fraction,parts
from derivatives_r5 import gradient
from dispersion_r5 import d2
from stability_r5 import lowest
from scipy.integrate import quad
K=627.509474;res={}
def save(k,v):
 res[k]=v;open('results_R5.json','w').write(json.dumps(res,indent=2));print(k,v,flush=True)
def finite(f,x,h=.001):
 return np.array([(f(x+v.reshape(x.shape))-f(x-v.reshape(x.shape)))/(2*h) for v in np.eye(x.size)*h]).reshape(x.shape)
grid=(24,10,20);H=np.array([[0.,0,0],[0,0,1.4]]);W=np.array([[0.,0,0],[1.43,0,1.1],[-1.43,0,1.1]]);els=['O','H','H']
# math independent integration
bs=np.logspace(-5,5,31);f,df=sr_fraction(bs);ref=np.array([quad(lambda t:(8/3)*(1-1.5*t+.5*t**3)*(-np.expm1(-b*t*t)),0,1,epsabs=1e-12)[0] for b in bs]);save('sr_fraction',dict(maxerr=float(max(abs(f-ref))),limits=[float(f[0]),float(f[-1])]))
for m in ['hf','mp2','lda','pbe']:
 a=old(els,W,method=m,grid=grid)['E'];b=scf(els,W,method=m,grid=grid)['E'];save('regression_'+m,dict(old=a,new=b,delta=b-a))
a=scf(els,W,method='pbe',grid=grid)['E'];b=scf(els,W,method='pbe0',ax=0,grid=grid)['E'];save('hybrid_zero',dict(delta=b-a));
b=scf(els,W,method='pbe0',grid=grid)['E'];c=scf(els,W,method='pbe0',grid=grid,eri='chol')['E'];save('hybrid_dense_chol',dict(E=b,chol=c,delta=c-b))
bas=basis(tuple(['H','H']),'6-31g');z=np.ones(2);_,_,g=integrals_raw(H,z,*bas,0.,-1.);_,_,gl=integrals_raw(H,z,*bas,0.,.3);_,_,g0=integrals_raw(H,z,*bas,0.,0.);_,_,ginf=integrals_raw(H,z,*bas,0.,1e5);save('lr_integrals',dict(zero=float(np.max(abs(g0))),large=float(np.max(abs(g-ginf))),symmetry=float(np.max(abs(gl-gl.transpose(2,3,0,1)))),psd_min=float(np.linalg.eigvalsh(gl.reshape(16,16))[0])))
for label,e,x,me,ba in [('H2',['H','H'],H,'pbe0','sto-3g'),('H2O',els,W,'pbe0','sto-3g'),('H2_p',['H','H'],H,'pbe','6-31g(d,p)-6d')]:
 t=time.time();out,g=gradient(e,x,name=ba,method=me,grid=grid);fd=finite(lambda y:scf(e,y,name=ba,method=me,grid=grid,screen=0.)['E'],x);save('grad_'+label,dict(E=out['E'],maxerr=float(np.max(abs(g-fd))),translation=float(np.linalg.norm(g.sum(axis=0))),analytic=g.tolist(),fd=fd.tolist(),seconds=time.time()-t))
for me in ['pbe0','lc-lda-pbec']:
 o,d=scf(['H','H'],H,method=me,grid=grid,details=True);a=lowest(o,d);a.pop('mode',None);save('stability_'+me,a)
# D2 derivative and asymptote
x=np.array([[0.,0,0],[0,0,6.]]);e,g=d2(['O','O'],x);fd=finite(lambda y:d2(['O','O'],y)[0],x,1e-4);save('dispersion',dict(E=e,maxerr=float(np.max(abs(g-fd))),ratio=d2(['O','O'],x*4)[0]/d2(['O','O'],x*2)[0],expected_far=1/64))
# solvent frozen density vs total SCF
for n in [50,100]:
 out,g=gradient(['H','H'],H,method='pbe0',grid=grid,dielectric=78.4,surface_n=n);fd=finite(lambda y:scf(['H','H'],y,method='pbe0',grid=grid,screen=0.,dielectric=78.4,surface_n=n)['E'],H);save('solv_grad_'+str(n),dict(E=out['E'],polar=out['solvation_electrostatic'],maxerr=float(np.max(abs(g-fd))),gradient=g.tolist(),translation=float(np.linalg.norm(g.sum(axis=0)))))
