"""Retrospective discrete energy-only oracle. No new electronic calculations.
Each query reveals a stored frame energy. Geometry/arclength known in advance.
Never treat interpolation as electronic gradient or as stationary-point proof.
"""
from zipfile import ZipFile
from pathlib import Path
import argparse
import numpy as np,json
from scipy.interpolate import PchipInterpolator
K=627.509474
M={'H':1.007825,'O':15.994915,'Si':27.976927}
def read(s):
 lines=s.decode().splitlines();n=int(lines[0]);x=[];e=[];els=None
 for i in range(0,len(lines),n+2):
  assert int(lines[i])==n
  e.append(float(lines[i+1].split()[-1]));p=[r.split() for r in lines[i+2:i+2+n]];es=[r[0] for r in p];assert els is None or es==els;els=es;x.append([[float(v) for v in r[1:4]] for r in p])
 return els,np.array(x),np.array(e)
def aligned(a,b,m):
 a=a-np.average(a,axis=0,weights=m);b=b-np.average(b,axis=0,weights=m);u,s,v=np.linalg.svd((b*m[:,None]).T@a);return a,b@u@np.diag([1,1,np.linalg.det(u@v)])@v
def arc(x,m):
 d=[0.]
 for a,b in zip(x[:-1],x[1:]):
  a,b=aligned(a,b,m);d.append(d[-1]+np.linalg.norm((b-a)*np.sqrt(m[:,None])))
 return np.array(d)/d[-1]
def adaptive(t,energy,budget):
 n=len(t);seen={};history=[]
 def query(i):
  if i not in seen:seen[i]=float(energy[i]);history.append(i)
 for i in sorted(set(np.linspace(0,n-1,min(5,budget)).round().astype(int))):query(i)
 # Priority based on last direct midpoint residual plus interval width; no withheld energy used.
 priority={};last=0
 while len(seen)<budget:
  ids=sorted(seen);spl=PchipInterpolator(t[ids],[seen[i] for i in ids]);options=[]
  for l,r in zip(ids[:-1],ids[1:]):
   if r-l<2:continue
   j=min(range(l+1,r),key=lambda k:abs(t[k]-(t[l]+t[r])/2));w=t[r]-t[l]
   s=w*(1+min(10,priority.get((l,r),0)/.2))+.1*abs(seen[r]-seen[l])*w
   options.append((s,l,r,j))
  if not options:break
  _,l,r,j=max(options);pred=float(spl(t[j]));query(j);err=abs(seen[j]-pred);priority[l,j]=priority[j,r]=err
 return sorted(seen),history
def metrics(t,y,ids):
 p=PchipInterpolator(t[ids],y[ids]);yp=p(t);test=np.setdiff1d(np.arange(len(t)),ids);k=int(np.argmax(y));kh=int(np.argmax(yp));return dict(mae=float(np.mean(abs(yp[test]-y[test]))),max_error=float(np.max(abs(yp[test]-y[test]))),true_peak=float(y[k]),pred_peak=float(yp[kh]),peak_error=float(abs(yp[kh]-y[k])),arc_error=float(abs(t[kh]-t[k])),actual_best_sample=float(max(y[ids])),indices=[int(i) for i in ids],prediction=yp.tolist())
parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--data-dir',default='/mnt/data');args=parser.parse_args()
results={}
for filename in ['Rota_C(2).zip','Rota_P14.zip','NEB_TS.zip']:
 with ZipFile(Path(args.data_dir)/filename) as z:
  paths=[p for p in z.namelist() if p.endswith('Full_trj.xyz') or p.endswith('_MEP_trj.xyz')]
  for p in paths:
   el,x,e=read(z.read(p));t=arc(x,np.array([M[a] for a in el]));keep=np.r_[True,np.diff(t)>1e-10];t=t[keep];y=(e[keep]-e[0])*K;n=len(t);budget=17 if n>30 else 6
   if n<=budget:continue
   ids,h=adaptive(t,y,budget);u=np.linspace(0,n-1,budget).round().astype(int);a,b=metrics(t,y,ids),metrics(t,y,u);results[p]=dict(n=n,budget=budget,arc=t.tolist(),energy=y.tolist(),adaptive=a,uniform=b,history=[int(i) for i in h]);print(p,n,budget,'MAE',round(b['mae'],4),round(a['mae'],4),'peak err',round(b['peak_error'],4),round(a['peak_error'],4),flush=True)
Path('archive_mesh_results.json').write_text(json.dumps(results,indent=2,allow_nan=False))
