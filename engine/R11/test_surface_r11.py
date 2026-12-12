import bootstrap_r11
from surface_r11 import *
from solvent_r11 import Cavity
from solvent_r9 import Cavity as Old
from resources_r7 import Resources
import json
rng=np.random.default_rng(23);res=Resources(700,'scratch',64);out={}
# conductor limit and finite dielectric model limitation, several orientations
for n in (50,100,200,400):
 for scheme in ('fibonacci','antipodal'):
  cav=Cavity(np.zeros((1,3)),np.array([3.]),n,res,'dense',scheme=scheme);err=[];energies=[]
  for d in np.random.default_rng(8).normal(size=(12,3)):
   a=.9*d/np.linalg.norm(d);r=np.linalg.norm(cav.p-a,axis=1);v=erf(r/(np.sqrt(2)*cav.s))/r;q,_=cav.solve(-v);energies.append(float(.5*v@q))
  exact=sphere_exact(3,.9,np.inf);out[f'{scheme}_{n}']=dict(max_error=max(abs(np.array(energies)-exact)),rotation_span=np.ptp(energies),mean=np.mean(energies),reference=exact)
# check physically exact finite epsilon differs from scaled conductor
out['finite_dielectric']={str(e):dict(exact=sphere_exact(3,.9,e),conductor_scaled=(1-1/e)*sphere_exact(3,.9,np.inf)) for e in (2.,4.,78.4)}
x=np.array([[0.,0.,0.],[1.4,.3,.9],[-1.3,.1,1.1]]);r=np.array([2.9,2.2,2.2]);v=rng.normal(size=x.shape);v/=np.linalg.norm(v);gamm=np.array([.0001,.0002,.0003]);e,g=area_energy(x,r,100,gamm,scheme="antipodal");fd=(area_energy(x+1e-4*v,r,100,gamm,scheme="antipodal")[0]-area_energy(x-1e-4*v,r,100,gamm,scheme="antipodal")[0])/2e-4;out['area']=dict(E=e,directional=float((g*v).sum()),fd=fd,error=abs(fd-(g*v).sum()),force_sum=np.linalg.norm(g.sum(0)));assert out['area']['error']<1e-8
print(json.dumps(out,indent=2));open('surface_tests.json','w').write(json.dumps(out,indent=2))
