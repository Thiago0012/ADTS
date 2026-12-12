"""Endpoint-only exploratory path construction, optional memory geometry proposals.
CNDO-G has not been validated for reactive energetics; every output is exploratory.
All energies and gradients are computed on the same model. No TS reference read here.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('NUMBA_NUM_THREADS','1')
from pathlib import Path
import sys,json,time,hashlib,argparse
D=Path(__file__).resolve().parent;sys.path.insert(0,str(D/'ADTS_Motor_Independente_v0.17'))
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import minimize
from semi_gradient_r6 import gradient
from saddle_reference import refine,Oracle
A=.529177210903;K=627.509474

def align(x,y):
 a=x.mean(0);b=y.mean(0);u,_,v=np.linalg.svd((y-b).T@(x-a));return (y-b)@u@np.diag([1,1,np.linalg.det(u@v)])@v+a

def vib(x):
 y=x-x.mean(0);T=np.column_stack([np.tile(v,len(x)) for v in np.eye(3)]+[np.cross(v,y).ravel() for v in np.eye(3)]);return null_space(T.T)

def xyz(path,els,x,comment):
 path.write_text(f'{len(els)}\n{comment}\n'+''.join(f'{a} '+ ' '.join(f'{b*A:.12f}' for b in r)+'\n' for a,r in zip(els,x)))

def read_xyz(p):
 l=Path(p).read_text().splitlines();n=int(l[0]);a=[r.split() for r in l[2:2+n]];assert len(a)==n;return [r[0] for r in a],np.array([[float(v)/A for v in r[1:4]] for r in a])

def search(el,x,y,charge,mult,out,images=7,maxiter=45,budget=3000,memory=(),maxref=12,branches=2):
 if images<3 or branches<1 or budget<1 or maxiter<1 or maxref<0:raise ValueError("Invalid search limits")
 out=Path(out);out.mkdir(parents=True,exist_ok=True);x=np.asarray(x);y=align(x,np.asarray(y));mid=(x+y)/2;u=(y-x).ravel();length=np.linalg.norm(u)
 if length<1e-6:raise ValueError('Indistinguishable endpoints in fixed atom order')
 u/=length;Q=vib(mid);u=Q@(Q.T@u)
 if Q.shape[1]<2 or np.linalg.norm(u)<1e-8:raise ValueError("Search requires >=2 vibrational degrees and a non-rigid endpoint chord")
 u/=np.linalg.norm(u);W=Q@null_space((u@Q)[None,:]);cache={};calls=0;failures=0;t0=time.monotonic()
 def eg(z):
  nonlocal calls,failures
  a=np.ascontiguousarray(z,float);k=a.tobytes()
  if k not in cache:
   if calls>=budget:raise RuntimeError('evaluation budget reached')
   calls+=1
   try:o,g=gradient(el,a,charge,mult);cache[k]=(o['E'],g.ravel())
   except Exception:
    failures+=1;raise
  return cache[k]
 # No energies from a different model are compared. Memory only proposes geometry.
 rad={'H':.31,'C':.76,'N':.71,'O':.66,'F':.57,'Na':1.66,'Al':1.21,'Si':1.11,'Cl':1.02};i,j=np.triu_indices(len(x),1);scale=np.array([1.15*(rad[el[a]]+rad[el[b]]) for a,b in zip(i,j)]);score=abs(1/(1+(np.linalg.norm((x[i]-x[j])*A,axis=1)/scale)**6)-1/(1+(np.linalg.norm((y[i]-y[j])*A,axis=1)/scale)**6));w=None
 for k in np.argsort(-score):
  a,b=i[k],j[k];d=np.zeros_like(x);d[a]=mid[a]-mid[b];d[b]=-d[a];v=W.T@d.ravel()
  if np.linalg.norm(v)>1e-8:w=v/np.linalg.norm(v);break
 if w is None:w=np.zeros(W.shape[1])
 result=dict(model='CNDO-G gas experimental',reference_eligible=False,charge=charge,multiplicity=mult,elements=el,dimension=Q.shape[1],images=images,budget=budget,branches=[],candidates=[],memory=[],status='exploratory_only')
 def save():
  result.update(calls=calls,failures=failures,seconds=time.monotonic()-t0);(out/'result.json').write_text(json.dumps(result,indent=2))
 eR,gR=eg(x);eP,gP=eg(y);result.update(E_R=eR,E_P=eP,grad_R=float(np.linalg.norm(gR)),grad_P=float(np.linalg.norm(gP)))
 # Fixed-plane constrained minimization, not NEB or IRC; radius penalty absent.
 for ib in range(branches):
  branch=[];result['branches'].append(branch)
  for t in np.linspace(0,1,images):
   anchor=(1-t)*x+t*y;z0=np.zeros(W.shape[1]) if ib==0 else (.35*np.sin(np.pi*t)*w)*(1 if ib%2 else -1)
   try:
    def fun(q):
     E,g=eg(anchor+(W@q).reshape(x.shape));return E,W.T@g
    if t in (0,1):q=np.zeros_like(z0);success=True;msg='fixed endpoint (not optimized)'
    else:
     r=minimize(fun,z0,jac=True,method='L-BFGS-B',bounds=[(-.65,.65)]*len(z0),options=dict(maxiter=maxiter,gtol=2e-5,ftol=1e-12,maxls=15));q=r.x;success=bool(r.success);msg=str(r.message)
    z=anchor+(W@q).reshape(x.shape);E,g=eg(z);gp=float(np.linalg.norm(W.T@g));rec=dict(t=float(t),E=E,full_grad=float(np.linalg.norm(g)),perp_grad=gp,optimization_success=success,message=msg,bound_active=bool(np.any(abs(q)>.6499)),displacement=float(np.linalg.norm(q)),x=z.tolist());branch.append(rec)
    xyz(out/f'path{ib}_{len(branch)-1:02}.xyz',el,z,f'CNDO-G constrained path branch {ib}, t={t:.3f}, not IRC');save()
   except Exception as ex:branch.append(dict(t=float(t),error=str(ex)));save()
 # Local maxima, not global max with endpoints excluded (avoid fake maxima).
 proposals=[]
 for b,branch in enumerate(result['branches']):
  for k in range(1,len(branch)-1):
   r=branch[k];a=branch[k-1];c=branch[k+1]
   if all('E'in z for z in (r,a,c)) and r['E']>max(a['E'],c['E']):proposals.append((f'path{b}_{k:02}',np.array(r['x'])))
  ok=[r for r in branch[1:-1] if 'E'in r]
  if ok and not any(p[0].startswith(f'path{b}_') for p in proposals):proposals.append((f'fallback{b}_not_max',np.array(max(ok,key=lambda r:r['E'])['x'])))
 for name,z in memory:
  z=align(mid,np.asarray(z));proposals.append((name,z));result['memory'].append(name)
 unique=[]
 for name,z in proposals:
  if all(np.sqrt(np.mean(np.sum((align(v,z)-v)**2,axis=1)))*A>.03 for _,v in unique):unique.append((name,z))
 for k,(name,z) in enumerate(unique):
  row=dict(name=name,seed=z.tolist());result['candidates'].append(row)
  try:
   e,g=eg(z);V=vib(z);row.update(E_seed=e,gradient_seed=float(np.linalg.norm(g)))
   def gg(q):return V.T@eg(z+(V@q).reshape(z.shape))[1]
   def hh(q):
    h=.002;return np.column_stack([(gg(q+d)-gg(q-d))/(2*h) for d in np.eye(V.shape[1])*h])
   # Existing B03, no altered convergence criteria; may refuse outside index-one region.
   ans=refine(Oracle(gg,hh),np.zeros(V.shape[1]),rho=.25,maxiter=maxref,gtol=2e-5,ctol=1e-5,maxdist=1.5);zz=z+(V@np.array(ans['x'])).reshape(z.shape);e,g=eg(zz);row.update(refiner=ans,E=e,full_gradient=float(np.linalg.norm(g)),x=zz.tolist(),classification='unconfirmed_candidate');xyz(out/f'candidate{k:02}.xyz',el,zz,name+' CNDO-G unconfirmed')
   if ans['status']=='saddle' and np.linalg.norm(g)<2e-5:
    Vf=vib(zz);h=.001;H=np.column_stack([Vf.T@(eg(zz+(Vf@v).reshape(zz.shape))[1]-eg(zz-(Vf@v).reshape(zz.shape))[1])/(2*h) for v in np.eye(Vf.shape[1])*h]);eig=np.linalg.eigvalsh((H+H.T)/2);row['full_eigenvalues']=eig.tolist();row['classification']='semi_saddle_only' if eig[0]<-1e-5 and eig[1]>1e-5 else 'unconfirmed_candidate'
  except Exception as ex:row['error']=str(ex)
  save()
 save();return result

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('reactant');p.add_argument('product');p.add_argument('--charge',type=int,required=True);p.add_argument('--multiplicity',type=int,required=True);p.add_argument('--out',required=True);p.add_argument('--images',type=int,default=7);p.add_argument('--maxiter',type=int,default=45);p.add_argument('--maxref',type=int,default=12);p.add_argument('--budget',type=int,default=3000);p.add_argument('--memory',nargs='*',default=[]);p.add_argument('--accept-fixed-atom-order',action='store_true');a=p.parse_args();el,x=read_xyz(a.reactant);ep,y=read_xyz(a.product)
 if el!=ep or not a.accept_fixed_atom_order:raise ValueError('Explicit fixed atom mapping required')
 mem=[]
 for f in a.memory:
  e,z=read_xyz(f)
  if e!=el:raise ValueError('Memory atom order mismatch')
  mem.append((Path(f).stem,z))
 search(el,x,y,a.charge,a.multiplicity,a.out,a.images,a.maxiter,a.budget,mem,a.maxref)
