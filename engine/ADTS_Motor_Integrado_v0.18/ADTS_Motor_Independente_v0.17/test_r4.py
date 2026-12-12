import time,json,traceback
import numpy as np
from pathlib import Path
from scipy.optimize import minimize_scalar
from scipy.spatial.transform import Rotation
from engine import scf
from engine_r4 import scf as newscf
from semiempirical_r4 import scf_valence
from stability_r4 import analyze
from smooth_solvent_r4 import surface
from scipy.special import erf
out={}
def test(k,f):
 try:
  t=time.perf_counter();v=f();out[k]=dict(result=v,seconds=time.perf_counter()-t)
 except Exception as e:out[k]=dict(error=str(e),traceback=traceback.format_exc())
 Path('results_R4.json').write_text(json.dumps(out,indent=2));print(k,str(out[k])[:500],flush=True)
water=np.array([[0,0,0],[1.43233673,0,1.10715266],[-1.43233673,0,1.10715266]])
oh=np.array([[0,0,0],[0,0,1.83]])
for k,el,x,c,m in [('H2',['H','H'],[[0,0,0],[0,0,1.4]],0,1),('H2O',['O','H','H'],water,0,1),('OH-',['O','H'],oh,-1,1),('SiH4',['Si','H','H','H','H'],np.vstack([[0,0,0],np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])*1.62]),0,1),('NaH',['Na','H'],[[0,0,0],[0,0,3.57]],0,1),('AlH3',['Al','H','H','H'],[[0,0,0],[3,0,0],[-1.5,2.598,0],[-1.5,-2.598,0]],0,1)]:
 test('semi_'+k,lambda el=el,x=x,c=c,m=m:scf_valence(el,x,c,m))
rot=Rotation.from_rotvec([.2,.4,-.5]).as_matrix()
test('semi_water_invariance',lambda:dict(delta_E=scf_valence(['O','H','H'],water@rot.T+[2,3,4])['E']-out['semi_H2O']['result']['E'],charge_sum=sum(out['semi_H2O']['result']['charges'])))
def h2scan():
 r=np.linspace(1.,4.,13);es=[scf_valence(['H','H'],[[0,0,0],[0,0,t]])['E'] for t in r];ref=[scf(['H','H'],[[0,0,0],[0,0,t]])['E'] for t in r];opt=minimize_scalar(lambda t:scf_valence(['H','H'],[[0,0,0],[0,0,t]])['E'],bounds=(.7,3),method='bounded');return dict(r=r.tolist(),semi=es,hf=ref,relative_rmse_kcal=float(np.sqrt(np.mean(((np.array(es)-min(es))-(np.array(ref)-min(ref)))**2))*627.509474),minimum_bohr=opt.x)
test('H2_scan',h2scan)
for r in (1.4,3.,5.):test('stability_H2_'+str(r),lambda r=r:analyze(['H','H'],[[0,0,0],[0,0,r]],follow=True))
test('stability_water',lambda:analyze(['O','H','H'],water))
test('stability_OH',lambda:analyze(['O','H'],oh,mult=2))
def born():
 res=[];R=3.;eps=78.4;ref=-(1-1/eps)/(2*R)
 for n in (50,100,200,400):
  p,s,A,w=surface(np.zeros((1,3)),np.array([R]),n);v=erf(R/(np.sqrt(2)*s))/R;e=-(1-1/eps)*v@np.linalg.solve(A,v)/2;res.append(dict(n=n,E=e,relative_error=abs(e-ref)/abs(ref),min_eig=float(np.linalg.eigvalsh(A)[0])))
 return res
test('born',born)
def solvent_scan(el,x,c):
 gas=scf(el,x,c);res=[]
 for n in (50,100,200,400):
  try:
   a=newscf(el,x,c,dielectric=78.4,surface_n=n);res.append(dict(n=n,E=a['E'],delta_kcal=(a['E']-gas['E'])*627.509474,meta=a['solvent_meta']))
  except Exception as e:res.append(dict(n=n,error=str(e)))
 return res
test('smooth_water',lambda:solvent_scan(['O','H','H'],water,0))
test('smooth_OH-',lambda:solvent_scan(['O','H'],oh,-1))
def derivative():
 el=['O','H','H'];v=np.zeros_like(water);v[1,0]=1.;vals=[]
 for n in (50,100,200):
  E=lambda t:newscf(el,water+t*v,dielectric=78.4,surface_n=n)['E'];a=E(0.);rr=[]
  for h in (.004,.002,.001):
   p=E(h);m=E(-h);rr.append(dict(h=h,g=(p-m)/(2*h),H=(p+m-2*a)/h**2))
  vals.append(dict(n=n,values=rr,rotation_delta=(newscf(el,water@rot.T,dielectric=78.4,surface_n=n)['E']-a)*627.509474))
 return vals
test('smooth_derivative',derivative)
test('vacuum_limit',lambda:dict(delta=newscf(['O','H','H'],water,dielectric=1.,surface_n=50)['E']-scf(['O','H','H'],water)['E']))
from adts_el import read_xyz
for p in sorted(Path('inputs').glob('0*.xyz')):
 el,x=read_xyz(p);test('semi_route_'+p.stem,lambda el=el,x=x:scf_valence(el,x,-1,1))
