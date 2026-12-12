import numpy as np,json
from scipy.linalg import solve
from solvent import sphere,cavity,matrix,ReactionField
from engine import scf,basis
from pathlib import Path
out={};eps=78.4;f=1-1/eps;R=3.;ref=-f/(2*R);out['born_ref']=ref;out['born']=[]
for n in (50,100,200,400):
 p,s=cavity(np.zeros((1,3)),np.array([R]),n);A=matrix(p,s);from scipy.special import erf
 v=erf(R/(np.sqrt(2)*s))/R;q=-f*solve(A,v,assume_a='pos');out['born'].append(dict(n=n,E=.5*float(v@q),q=float(q.sum())))
print(out,flush=True);Path('solvent_test.json').write_text(json.dumps(out,indent=2))
for el,x,ch,name in [(['O','H','H'],[[0,0,0],[1.814,0,0],[-.454,1.756,0]],0,'water'),(['O','H'],[[0,0,0],[1.83,0,0]],-1,'OH_minus')]:
 x=np.array(x);o=scf(el,x,ch,1,'sto-3g','hf');rows=[]
 for e,n in [(1.,50),(eps,50),(eps,100),(eps,200)]:
  a=scf(el,x,ch,1,'sto-3g','hf',dielectric=e,surface_n=n);rows.append(dict(n=n,delta_E=a['E']-o['E'],**a));print(name,e,n,rows[-1],flush=True)
 out[name]=rows;Path('solvent_test.json').write_text(json.dumps(out,indent=2))
