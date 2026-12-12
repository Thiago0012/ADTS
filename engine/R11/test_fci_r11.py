import bootstrap_r11
import numpy as np,json,time
from historical_fci_r1 import energy
from optimize_r11 import minimize_molecule
from exploration_r11 import discover
from pes_r10 import Cached
from vibrations_r10 import classify
from input_r7 import write_xyz
class FCI:
 def __init__(self,na,nb,n):self.na=na;self.nb=nb;self.n=n;self.calls=0;self.energies=0;self.memo={};self.ecache={}
 def E(self,x):
  k=np.asarray(x).tobytes()
  if k not in self.ecache:self.energies+=1;self.ecache[k]=energy(x,self.na,self.nb)
  return self.ecache[k]
 def eg(self,x):
  k=np.asarray(x).tobytes()
  if k not in self.memo:
   self.calls+=1;h=1e-4;eye=np.eye(x.size).reshape(-1,*x.shape);g=np.array([(self.E(x+h*v)-self.E(x-h*v))/(2*h) for v in eye]).reshape(x.shape);self.memo[k]=(self.E(x),g)
  return self.memo[k]
o=FCI(1,1,2);x=np.array([[0.,0.,0.],[0.,0.,2.15]]);z,r=minimize_molecule(o,x,np.full(2,1.007825),gtol=1e-6,maxcycles=12,trust=.25);out=dict(H2=dict(optimizer=r,bond_bohr=float(np.linalg.norm(z[1]-z[0])),energy_calls=o.energies,eg_calls=o.calls));print('H2',out['H2']['bond_bohr'],r['classification']['kind'],r['classification']['gradient_norm'],o.energies,flush=True);assert r['success'];write_xyz('H2_FCI_min.xyz',['H','H'],z,'FCI/STO-3G optimization');json.dump(out,open('fci_tests.json','w'),indent=2)
o=FCI(2,1,3)
def geom(q):return np.array([[0.,0.,-q[0]],[0.,0.,0.],[0.,0.,q[1]]])
def eg(q):
 x=geom(q);E,g=o.eg(x);return E,np.array([-g[0,2],g[2,2]])
p=Cached(eg);res=discover(p.eg,[1.39,3.8],[3.8,1.39],mesh=9,limit=4,gtol=1e-6,relax=False,maxiter=40);rows=[]
for root in res['roots']:
 x=geom(root);c,_=classify(o,x,np.full(3,1.007825),gtol=1e-5);rows.append(dict(q=root,classification=c,barrier_relative_H2_H=(c['E']-(out['H2']['optimizer']['classification']['E']+energy(np.zeros((1,3)),1,0)))*627.509474));write_xyz('H3_FCI_saddle.xyz',['H']*3,x,c['kind']);print('H3',root,c['kind'],c['gradient_norm'],c['frequencies_cm1'],flush=True)
out['H3']=dict(discovery=res,full=rows,eg_calls=o.calls,energy_calls=o.energies,warning='finite ends not certified minima; no connectivity claim');json.dump(out,open('fci_tests.json','w'),indent=2);assert any(r['classification']['kind']=='index1' for r in rows)
