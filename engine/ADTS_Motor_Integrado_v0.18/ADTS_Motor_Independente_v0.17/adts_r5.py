"""ADTS Dev17/R5: independent hybrid KS engine. Experimental, not a production TS release."""
import argparse,json,sys,hashlib
from pathlib import Path
import numpy as np
from adts_el import read_xyz,vib_basis
from basis_data import BASES
from engine_r5 import scf
from derivatives_r5 import gradient
from dispersion_r5 import d2
from solvent_gradient_r5 import area
from saddle_reference import Oracle as SaddleOracle,refine
from stability_r5 import lowest,spin_lowest
K=627.509474
class Oracle:
 def __init__(self,els,charge,mult,method,name,grid,ax,omega,unrestricted,dielectric,surface_n,disp,area_gamma,budget,eri):
  self.els=els;self.q=charge;self.m=mult;self.me=method;self.ba=name;self.grid=grid;self.ax=ax;self.omega=omega;self.us=unrestricted;self.ep=dielectric;self.n=surface_n;self.disp=disp;self.gamma=area_gamma;self.budget=budget;self.eri=eri;self.calls=0;self.cache={}
  if budget<1:raise ValueError('Positive SCF budget required')
  if disp is not None and (not np.isfinite(disp) or disp<0):raise ValueError('Invalid dispersion scale')
  if area_gamma is not None and (dielectric is None or not np.isfinite(area_gamma) or area_gamma<0):raise ValueError('Area term needs continuum and nonnegative gamma')
 def eg(self,x,need_gradient=False):
  x=np.asarray(x,float).reshape(-1,3);key=x.tobytes();row=self.cache.get(key)
  if row is not None and (not need_gradient or row[1] is not None):return row
  if self.calls>=self.budget:raise RuntimeError('SCF budget exhausted')
  self.calls+=1
  if need_gradient:
   if self.eri!='dense':raise ValueError('Analytic gradients currently use dense unscreened ERIs')
   o,g=gradient(self.els,x,self.q,self.ba,self.me,self.grid,self.ax,self.ep,self.n,self.disp,area_gamma=self.gamma,mult=self.m,unrestricted=self.us,omega=self.omega)
  else:
   o=scf(self.els,x,self.q,self.m,self.ba,self.me,grid=self.grid,ax=self.ax,omega=self.omega,unrestricted=self.us,dielectric=self.ep,surface_n=self.n,eri=self.eri);g=None
   if self.disp is not None:e,_=d2(self.els,x,self.disp);o['E']+=e;o['dispersion']=e
   if self.gamma is not None:a,_=area(self.els,x,self.n);o['E']+=a*self.gamma;o['area_nonpolar']=a*self.gamma
  self.cache[key]=(o,g);return o,g
 def energy(self,x):return self.eg(x)[0]['E']
 def g(self,x):return self.eg(x,True)[1].ravel()
 def H(self,x,h=.003):
  v=np.asarray(x).ravel();H=np.column_stack([(self.g(v+d)-self.g(v-d))/(2*h) for d in np.eye(len(v))*h]);return (H+H.T)/2

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('operation',choices=['energy','gradient','hessian','stability','audit-solvent','refine']);p.add_argument('xyz');p.add_argument('--charge',type=int,default=0);p.add_argument('--multiplicity',type=int,default=1);p.add_argument('--method',choices=['pbe','pbe0','lc-lda-pbec'],default='pbe0');p.add_argument('--basis',choices=list(BASES),default='sto-3g');p.add_argument('--grid',nargs=3,type=int,default=(30,12,24));p.add_argument('--exact-exchange',type=float,default=.25);p.add_argument('--omega',type=float,default=.3);p.add_argument('--unrestricted',action='store_true');p.add_argument('--eri',choices=['dense','chol'],default='dense');p.add_argument('--dielectric',type=float);p.add_argument('--surface-n',type=int,default=100);p.add_argument('--dispersion-s6',type=float);p.add_argument('--area-gamma',type=float,help='Optional uncalibrated Eh/bohr²');p.add_argument('--budget',type=int,default=200);p.add_argument('--output',required=True);a=p.parse_args();o=None;out=dict(version='ADTS-v0.17',operation=a.operation,status='inconclusive',settings=vars(a),units={'x':'bohr','E':'Eh','g':'Eh/bohr','H':'Eh/bohr²'},warnings=['Experimental method; no universal chemical accuracy','LC-LDAx/PBEc is not LC-wPBE or wB97X-D3','Continuum is not SMD; D2 is not D3'])
 try:
  el,x=read_xyz(a.xyz);out['input_sha256']=hashlib.sha256(Path(a.xyz).read_bytes()).hexdigest();out['elements']=el;out['x']=x.tolist();o=Oracle(el,a.charge,a.multiplicity,a.method,a.basis,tuple(a.grid),a.exact_exchange,a.omega,a.unrestricted,a.dielectric,a.surface_n,a.dispersion_s6,a.area_gamma,a.budget,a.eri)
  if a.operation=='stability':
   if a.dielectric is not None:raise ValueError('KS stability in solvent not validated')
   e,d=scf(el,x,a.charge,a.multiplicity,a.basis,a.method,grid=tuple(a.grid),ax=a.exact_exchange,omega=a.omega,unrestricted=a.unrestricted,eri=a.eri,details=True);o.calls+=1;out['electronic']=e;out['orbital_stability']=(spin_lowest if a.unrestricted else lowest)(e,d);out['status']='diagnostic'
  elif a.operation=='audit-solvent':
   if a.dielectric is None:raise ValueError('Specify dielectric')
   e,g=o.eg(x,True);o2=Oracle(el,a.charge,a.multiplicity,a.method,a.basis,tuple(a.grid),a.exact_exchange,a.omega,a.unrestricted,a.dielectric,2*a.surface_n,a.dispersion_s6,a.area_gamma,a.budget-o.calls,a.eri);e2,g2=o2.eg(x,True);o.calls+=o2.calls;de=abs(e2['E']-e['E'])*K;dg=float(np.max(abs(g2-g)));out.update(E=e['E'],E_refined=e2['E'],mesh_delta_kcal=de,mesh_delta_gradient=dg,mesh_gate=bool(de<=.1 and dg<=5e-4),status='diagnostic',warning='Mesh agreement is not validation of physical solvation or Hessian')
  elif a.operation=='refine':
   if a.dielectric is not None:raise ValueError('Solvent TS certification not approved')
   B=vib_basis(el,x);dim=B.shape[1]
   if dim<2:raise ValueError('Refiner needs at least two vibrational dimensions')
   def geom(q):return x+(B@q).reshape(x.shape)
   def gg(q):return B.T@o.g(geom(q))
   def hh(q):return np.column_stack([(gg(q+d)-gg(q-d))/.006 for d in np.eye(dim)*.003])
   r=refine(SaddleOracle(gg,hh),np.zeros(dim),rho=.12,maxiter=20,gtol=5e-6,ctol=1e-5,maxdist=.6);y=geom(np.array(r['x']));gy=o.g(y);Bv=vib_basis(el,y);H=np.column_stack([Bv.T@(o.g(y.ravel()+.003*v)-o.g(y.ravel()-.003*v))/.006 for v in Bv.T]);w=np.linalg.eigvalsh((H+H.T)/2);out.update(x=y.tolist(),E=o.energy(y),refiner=r,gradient_norm=float(np.linalg.norm(gy)),vib_eigenvalues=w.tolist(),frequencies_cm1=(np.sign(w)*np.sqrt(abs(w))*5140.487).tolist(),index=int(sum(w<-1e-6)))
   if r['status']=='saddle' and np.linalg.norm(gy)<1e-5 and sum(w<-1e-6)==1 and np.min(abs(w))>1e-6:out['status']='nuclear_index1_candidate';out['warnings'].append('Electronic stability and connectivity must be separately checked')
  else:
   e,g=o.eg(x,a.operation!='energy');out['electronic']=e;out['E']=e['E'];out['status']='ok_experimental'
   if g is not None:out['gradient']=g.tolist()
   if a.operation=='hessian':
    if a.dielectric is not None:raise ValueError('Solvent Hessian not validated')
    out['hessian']=o.H(x).tolist()
 except Exception as e:out['status']='inconclusive';out['error']=str(e)
 out['scf_evaluations']=0 if o is None else o.calls;Path(a.output).write_text(json.dumps(out,indent=2));print(out['status'],out.get('error',''));return 2 if out['status']=='inconclusive' else 0
if __name__=='__main__':sys.exit(main())
