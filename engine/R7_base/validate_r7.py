"""R7 targeted regressions and resource diagnostics. No external quantum engine."""
import sys,json,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent;sys.path[:0]=[str(ROOT.parent/'ADTS_Motor_Integrado_v0.18'),str(ROOT.parent/'ADTS_Motor_Integrado_v0.18'/'ADTS_Motor_Independente_v0.17')]
import numpy as np
from scipy.integrate import quad
from gaussian import boysvec,overlap,coeffs,coulomb,nuclear
from gaussian_general_r7 import coulomb_general,nuclear_general
from basis_r7 import basis,BASES,load_bse,PROVENANCE
from engine_r7 import scf
from engine_r5 import scf as old
from resources_r7 import Resources
from solvent_r7 import Cavity
from input_r7 import parse,write_xyz
from adts import preflight
from solvent import RAD,BOHR
r=Resources(1400,ROOT/'scratch',256);out={}
def save():Path('validation_r7.json').write_text(json.dumps(out,indent=2,default=lambda v:v.tolist() if isinstance(v,np.ndarray) else v.item() if isinstance(v,np.generic) else str(v)))
# Synthetic formatting fixture reproduces published historical coefficients; not new parameterization.
base=BASES['6-31+g(d,p)-6d'];el=['H','O','Si'];from basis_r7 import Z
fixture={'name':'Historical ADTS basis serialized in BSE shape; fixture only','version':'fixture','elements':{str(Z[e]):{'electron_shells':[dict(function_type='gto',angular_momentum=[l],exponents=[str(v) for v in ex],coefficients=[[str(v) for v in co]]) for ex,co,l in base[e]]} for e in el}}
Path('basis_fixture.json').write_text(json.dumps(fixture,indent=2));nm=load_bse('basis_fixture.json');b=basis(tuple(el),nm);orig=basis(tuple(el),'6-31+g(d,p)-6d');out['basis_import']={'orbitals':len(b[0]),'accepted':PROVENANCE[nm]['accepted'],'array_max_differences':[float(np.max(abs(a-b))) for a,b in zip(b,orig)]};save()
# General-angular recurrence checked against older implementation at d or lower, and independent same-center analytic nuclear integrals at f/g.
err=[];er=[];ng=[];ex=.7;A=np.zeros(3);B=np.array([.3,-.2,.4]);C=np.array([.1,.3,-.1]);rng=np.random.default_rng(3)
for l in [(0,0,0),(1,0,0),(2,0,0),(1,1,0)]:
 for m in [(0,0,0),(0,1,0),(0,0,2)]:
  I,w=coeffs(ex,.9,np.array(l),np.array(m),A,B);P=(ex*A+.9*B)/(ex+.9);p=ex+.9
  err.append(abs(nuclear_general(p,P,I,w,C)-nuclear(p,P,I,w,C)));er.append(abs(coulomb_general(p,P,I,w,p,P,I,w)-coulomb(p,P,I,w,p,P,I,w)))
for l in (3,4):
 L=np.array([l,0,0]);I,w=coeffs(ex,ex,L,L,A,A);S=overlap(ex,ex,L,L,A,A);V=nuclear_general(2*ex,A,I,w,A)/S
 # expectation 1/r = sqrt(2alpha)*Gamma(l+1)/Gamma(l+3/2)
 from math import gamma,sqrt
 vref=-sqrt(2*ex)*gamma(l+1)/gamma(l+1.5);ng.append(dict(l=l,calculated=V,reference=vref,error=abs(V-vref)))
 # high-angular electron repulsion self: positivity, permutation symmetry under coordinate axis exchange
 J,z=coeffs(ex,ex,np.array([0,l,0]),np.array([0,l,0]),A,A);c1=coulomb_general(2*ex,A,I,w,2*ex,A,I,w);c2=coulomb_general(2*ex,A,J,z,2*ex,A,J,z);ng[-1].update(eri=c1,eri_rotation_error=abs(c1-c2))
out['angular']={'legacy_nuclear_max':max(err),'legacy_eri_max':max(er),'high_l':ng,'boys_max_error':max(abs(boysvec(T,16)[n]-quad(lambda x:x**(2*n)*np.exp(-T*x*x),0,1,epsabs=1e-13)[0]) for T in [0,1,10,20,21,50,100] for n in [0,4,8,12,16])};save();print('angular',out['angular'],flush=True)
# Post-final edits targeted regression.
for name,el,x,method,ba,q,eps in [('H2',('H','H'),[[0,0,-.7],[0,0,.7]],'hf','sto-3g',0,None),('water',('O','H','H'),[[0,0,0],[1.43,0,1.1],[-1.43,0,1.1]],'pbe0','sto-3g',0,None),('water_polar',('O','H','H'),[[0,0,0],[1.43,0,1.1],[-1.43,0,1.1]],'hf','6-31g(d,p)-6d',0,None),('OHminus',('O','H'),[[0,0,0],[0,0,1.83]],'pbe0','sto-3g',-1,78.4)]:
 try:
  t=time.monotonic();kw=dict(charge=q,name=ba,method=method,grid=(18,8,16),dielectric=eps,surface_n=74);a=scf(el,np.array(x),res=r,**kw);b=old(el,np.array(x),eri='chol',**kw);out[name]=dict(new=a,old=b,delta=a['E']-b['E'],seconds=time.monotonic()-t)
 except Exception as e:out[name]=dict(error=repr(e))
 print(name,out[name].get('delta',out[name].get('error')),flush=True);save()
# High angular basis fixture: one-electron atomic H in s + f/g Cartesian test shells; no claim of basis quality.
for l in (3,4):
 try:
  ba='test-l'+str(l);BASES[ba]={'H':[([1.0],[1.0],0),([.7],[1.0],l)]};o=scf(['H'],np.zeros((1,3)),charge=0,mult=2,name=ba,method='hf',res=r);out[ba]=o
 except Exception as e:out[ba]={'error':repr(e)}
 print(ba,out[ba].get('E',out[ba].get('error')),flush=True);save()
