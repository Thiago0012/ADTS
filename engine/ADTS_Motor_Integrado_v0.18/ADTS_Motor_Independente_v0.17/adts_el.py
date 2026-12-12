"""ADTS R3: independent pilot electronic evaluator and local saddle refinement."""
import argparse,json,sys,hashlib
from pathlib import Path
import numpy as np
from scipy.linalg import null_space
from engine import scf,Oracle
from basis_data import BASES,Z
from saddle_reference import Oracle as SaddleOracle,refine
BOHR=.529177210903
MASS=dict(H=1.007825,He=4.002603,C=12.,N=14.003074,O=15.994915,F=18.998403,Na=22.989770,Al=26.981539,Si=27.976927,Cl=34.968853)
def read_xyz(path):
 lines=Path(path).read_text().splitlines();n=int(lines[0]);a=[l.split() for l in lines[2:] if l.strip()]
 if n<1 or len(a)!=n or any(len(r)!=4 or r[0] not in Z for r in a):raise ValueError('Invalid XYZ or unsupported element')
 x=np.array([r[1:] for r in a],float)/BOHR
 if not np.isfinite(x).all():raise ValueError('Invalid geometry')
 return [r[0] for r in a],x

def vib_basis(el,x):
 m=np.array([MASS[e] for e in el]);r=x-np.average(x,axis=0,weights=m);s=np.repeat(np.sqrt(m),3);rig=np.column_stack([np.tile(v,(len(x),1)).ravel() for v in np.eye(3)]+[np.cross(np.tile(v,(len(x),1)),r).ravel() for v in np.eye(3)]);return null_space((s[:,None]*rig).T)/s[:,None]

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('operation',choices=['energy','gradient','hessian','refine']);p.add_argument('xyz');p.add_argument('--charge',type=int,default=0);p.add_argument('--multiplicity',type=int,default=1);p.add_argument('--method',choices=['hf','mp2','lda','pbe'],default='hf');p.add_argument('--basis',choices=list(BASES),default='sto-3g');p.add_argument('--eri',choices=['dense','chol'],default='dense');p.add_argument('--budget',type=int,default=2000);p.add_argument('--derivative',choices=['auto','fd'],default='auto');p.add_argument('--grid',type=int,nargs=3,default=(45,14,28));p.add_argument('--dielectric',type=float,default=None);p.add_argument('--surface-n',type=int,default=74);p.add_argument('--output',required=True);a=p.parse_args();dest=Path(a.output)
 out=dict(status='inconclusive',operation=a.operation,method=a.method,basis=a.basis,charge=a.charge,multiplicity=a.multiplicity,eri=a.eri,grid=list(a.grid),phase='gas' if a.dielectric is None else 'pilot electrostatic continuum (single-point only)',units={'geometry':'bohr','energy':'Eh','gradient':'Eh/bohr','hessian':'Eh/bohr^2'},engine='ADTS-R3',input_sha256=None);o=None;ng=0
 try:
  if a.dielectric is not None and a.operation!='energy':raise ValueError('Solvent derivatives not validated: energy only')
  out['input_sha256']=hashlib.sha256(Path(a.xyz).read_bytes()).hexdigest();el,x=read_xyz(a.xyz);out['elements']=el;out['x']=x.tolist();o=Oracle(el,a.charge,a.multiplicity,a.basis,a.method,budget=a.budget,eri=a.eri,grid=tuple(a.grid),dielectric=a.dielectric,surface_n=a.surface_n);out['E']=o.energy(x);out['electronic']=next(iter(o.cache.values()));analytic=a.derivative=='auto' and a.method=='hf' and a.eri=='dense' and a.basis in ('sto-3g','6-31g')
  def g(y):
   nonlocal ng
   ng+=1
   if analytic:
    if o.calls>=a.budget:raise RuntimeError('Budget exhausted')
    o.calls+=1
    from hf_gradient import gradient
    return gradient(el,y,a.charge,a.multiplicity,a.basis)[1].ravel()
   return o.gradient(y).ravel()
  def H(y,h=.003):
   v=np.asarray(y).ravel();I=np.eye(len(v))*h;hess=np.column_stack([(g(v+d)-g(v-d))/(2*h) for d in I]);return (hess+hess.T)/2
  out['derivatives']='analytic HF s/p, Hessian FD of gradients' if analytic else 'central finite differences'
  if a.operation=='gradient':out['gradient']=g(x).reshape(-1,3).tolist()
  if a.operation=='hessian':out['gradient']=g(x).reshape(-1,3).tolist();out['hessian']=H(x).tolist()
  if a.operation=='refine':
   B=vib_basis(el,x);dim=B.shape[1];
   if dim<1:raise ValueError('No vibrational dimensions')
   def geom(q):return x+(B@q).reshape(x.shape)
   def gg(q):return B.T@g(geom(q))
   def hh(q):return B.T@H(geom(q))@B
   r=refine(SaddleOracle(gg,hh),np.zeros(dim),rho=.12,maxiter=30,gtol=5e-6,ctol=1e-5,maxdist=.6);y=geom(np.array(r['x']));Gy=g(y);By=vib_basis(el,y);Hy=By.T@H(y)@By;eig=np.linalg.eigvalsh(Hy);out.update(refiner=r,x=y.tolist(),E=o.energy(y),full_gradient_norm=float(np.linalg.norm(Gy)),vibrational_eigenvalues=eig.tolist(),frequencies_cm1=(np.sign(eig)*np.sqrt(abs(eig))*5140.487).tolist(),index=int(sum(eig< -1e-6)))
   out['status']='stationary_index1' if r['status']=='saddle' and np.linalg.norm(Gy)<1e-5 and sum(eig< -1e-6)==1 and np.min(abs(eig))>1e-6 else 'inconclusive'
  else:out['status']='ok'
 except Exception as e:out['error']=str(e)
 out['evaluations_scf']=0 if o is None else o.calls;out['gradient_requests']=ng;dest.write_text(json.dumps(out,indent=2));print(out['status'],out.get('error',''),dest);return 0 if out['status'] in ('ok','stationary_index1') else 2
if __name__=='__main__':sys.exit(main())
