import json,numpy as np
from pathlib import Path
from scipy.special import erf
from smooth_solvent_r4 import surface
from delta_model_r4 import DeltaModel
from engine import scf
from semiempirical_r4 import scf_valence
from r2_reference import energy
out={}
# Off-center charge is independent of central-charge normalization. Conductor limit.
R=3.;q=np.array([.9,0,0]);ref=-R/(2*(R**2-q@q));rows=[]
for n in (50,100,200,400):
 p,s,A,w=surface(np.zeros((1,3)),np.array([R]),n);d=np.linalg.norm(p-q,axis=1);v=erf(d/(np.sqrt(2)*s))/d;E=-.5*v@np.linalg.solve(A,v);rows.append(dict(n=n,E=E,relative_error=abs(E-ref)/abs(ref)))
out['offcenter_born']=dict(reference=ref,rows=rows)
# Exercise generic adapter on exact two-dimensional synthetic pairs, not an electronic benchmark.
lo=lambda q:(float(q@q),2*q)
hi=lambda q:(float(q@q+.1*np.sin(q[0])*np.cos(q[1])),2*q+.1*np.array([np.cos(q[0])*np.cos(q[1]),-np.sin(q[0])*np.sin(q[1])]))
m=DeltaModel(lo,hi)
for a in (-.5,0,.5):
 for b in (-.5,0,.5):m.observe([a,b])
m.fit();q=np.array([.2,.2]);e,g=hi(q);out['adapter']=dict(pred=m.predict(q),validation=m.check([(q,e,g)],.001,.01,.5))
# Guard failure tests.
for k,f in [('bad_spin',lambda:scf_valence(['H','H'],[[0,0,0],[0,0,1.4]],0,2)),('unsupported',lambda:scf_valence(['Xe'],[[0,0,0]])),('collision',lambda:scf_valence(['H','H'],[[0,0,0],[0,0,0]]))]:
 try:f();out[k]='UNEXPECTED ACCEPT'
 except Exception as ex:out[k]=str(ex)
 assert out[k]!='UNEXPECTED ACCEPT'
Path('audit_R4.json').write_text(json.dumps(out,indent=2));print(out)
