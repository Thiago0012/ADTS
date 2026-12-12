"""Endpoint-only pair-distance initialization inspired by IDPP (not an NEB or physical PES)."""
from pathlib import Path
import numpy as np,json
from scipy.optimize import minimize
W=Path(__file__).resolve().parent; A=.529177210903

def read(p):
 l=p.read_text().splitlines();n=int(l[0]);r=[a.split() for a in l[2:2+n]];return [a[0] for a in r],np.array([[float(v) for v in a[1:4]] for a in r])
def align(x,y):
 u,_,v=np.linalg.svd((y-y.mean(0)).T@(x-x.mean(0)));return (y-y.mean(0))@u@np.diag([1,1,np.linalg.det(u@v)])@v+x.mean(0)
def xyz(p,els,z,comment):p.write_text(f'{len(els)}\n{comment}\n'+''.join(f'{a} '+' '.join(f'{v:.12f}' for v in r)+'\n' for a,r in zip(els,z)))
def gen(x,y,n=9):
 i,j=np.triu_indices(len(x),1);r0=np.linalg.norm(x[i]-x[j],axis=1);r1=np.linalg.norm(y[i]-y[j],axis=1);y=align(x,y);ts=np.linspace(0,1,n);paths=[]
 for order in [list(range(n)),list(range(n-1,-1,-1))]:
  prev=x if order[0]==0 else y;out={}
  for k in order:
   t=ts[k];target=(1-t)*r0+t*r1;w=1/target**4;linear=(1-t)*x+t*y
   def fun(flat):
    z=flat.reshape(x.shape);d=z[i]-z[j];rr=np.linalg.norm(d,axis=1);err=rr-target;f=.5*np.sum(w*err**2);pair=(w*err/np.maximum(rr,1e-10))[:,None]*d;g=np.zeros_like(z);np.add.at(g,i,pair);np.add.at(g,j,-pair);return f,g.ravel()
   if k==0 or k==n-1:z=linear;ok=True;iters=0
   else:
    candidates=[]
    for start in (linear,prev):
     r=minimize(fun,start.ravel(),jac=True,method='L-BFGS-B',options=dict(maxiter=1200,gtol=1e-8,ftol=1e-14));z=align(prev,r.x.reshape(x.shape));candidates.append((fun(z.ravel())[0]+1e-4*np.sum((z-prev)**2),z,bool(r.success),int(r.nit)))
    _,z,ok,iters=min(candidates,key=lambda a:a[0]);prev=z
   out[k]=dict(t=float(t),x=z.tolist(),objective=float(fun(z.ravel())[0]),min_distance=float(np.min(np.linalg.norm(z[i]-z[j],axis=1))),linear_min_distance=float(np.min(np.linalg.norm(linear[i]-linear[j],axis=1))),success=ok,iterations=iters)
  paths.append([out[k] for k in range(n)])
 # Select continuous branch using only accumulated geometric path length and objective; not TS reference.
 def score(p):return sum(r['objective'] for r in p)+1e-4*sum(np.sum((np.array(b['x'])-np.array(a['x']))**2) for a,b in zip(p,p[1:]))
 return paths,int(np.argmin([score(p) for p in paths]))
