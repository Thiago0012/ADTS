"""R31.2 comparison, no reference changes. Timings serial and alternating."""
import bootstrap_r12
import json,time,tempfile,sys,os,platform,resource,importlib.metadata,argparse
from pathlib import Path
import numpy as np
from scipy.special import hyp1f1
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from gaussian_r5 import boysvec as old_boys
from eri_kernel_r312 import boysvec,column,records
from eri_kernel_r19 import column as old_column
from eri_control_r20 import evaluate as old_eval
from eri_control_r312 import evaluate
from energy_r28 import gradient as old_grad
from energy_r312 import gradient as new_grad
from resources_r7 import Resources
from basis_r7 import basis,Z
from contract_r30 import validate_gradient
from energy_r312 import specification
ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('mode',choices=['kernel','water','sn2']);ap.add_argument('output',type=Path);ap.add_argument('repetitions',type=int,nargs='?',default=3);args=ap.parse_args();mode=args.mode;out=args.output;reps=args.repetitions
if reps<1 or out.exists():ap.error('positive repetitions and fresh output path required')
set_num_threads(2);data={'mode':mode,'threads':2,'blas_threads':1,'python':platform.python_version(),'numpy':np.__version__,'scipy':importlib.metadata.version('scipy'),'numba':importlib.metadata.version('numba'),'affinity':sorted(os.sched_getaffinity(0)), 'memory_budget_MiB':1500,'chol_tol':1e-8,'records':[]}
def log(**v):
 data['records'].append(v);tmp=out.with_suffix(out.suffix+'.tmp');tmp.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n');os.replace(tmp,out);print(json.dumps(v),flush=True)
class ProfileResources(Resources):
 def __init__(self,*a,**k):super().__init__(*a,**k);self.events=[]
 def emit(self,stage,**kw):self.events.append((stage,time.perf_counter()))
 def phase_times(self):
  starts={};out={}
  pairs={'ERI_PAIR_PREPARATION':'ERI_PAIR','CHOLESKY_DIAGONAL':'CHOLESKY','GRADIENT_TWO_BODY_BEGIN':'GRADIENT_TWO_BODY','GRADIENT_ONE_BODY_BEGIN':'GRADIENT_ONE_BODY'}
  for stage,t in self.events:
   if stage in pairs:starts[pairs[stage]]=t
   if stage.endswith('_COMPLETE') and stage[:-9] in starts:out[stage[:-9]]=t-starts.pop(stage[:-9])
  return out
with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
 if mode=='kernel':
  err=rel=old_err=0.;count=0
  for T in np.r_[0.,np.geomspace(1e-14,1e4,200),19.999999,20.,20.000001]:
   for n in range(10):
    b=boysvec(T,n);o=old_boys(T,n);m=np.arange(n+1);ref=hyp1f1(m+.5,m+1.5,-T)/(2*m+1)
    err=max(err,float(np.max(abs(b-o))));rel=max(rel,float(np.max(abs((b-ref)/ref))));old_err=max(old_err,float(np.max(abs((o-ref)/ref))));count+=len(b)
  log(test='boys',values=count,max_abs_vs_R30=err,max_rel_vs_hyp1f1=rel,old_max_rel=old_err);assert err<1e-14 and rel<1e-11
 els=('O','H','H') if mode=='water' else ('C','H','H','H','Cl','Cl');x=np.array([[0,0,0],[.9572,0,0],[-.239,.927,0]]) if mode=='water' else np.array([[0,0,0],[1.065,0,0],[-.5325,.922317055030,0],[-.5325,-.922317055030,0],[0,0,-2.32],[0,0,2.32]])
 x=x/0.529177210903;charge=0 if mode=='water' else -1;name='sto-3g' if mode=='water' else '6-31+g(d,p)-6d';res=ProfileResources(1500,td,128);data.update(elements=list(els),geometry_bohr=x.tolist(),basis=name,charge=charge);kw=dict(name=name,charge=charge,method='hf',res=res,chol_tol=1e-8)
 if mode=='kernel':
  b=basis(els,name);i,j=np.tril_indices(len(b[0]));ij=np.column_stack((i,j));rec=records(x,b,ij,res);rng=np.random.default_rng(312);piv=np.array([0,7,len(i)//4,len(i)//2,3*len(i)//4,len(i)-1]);U=rng.normal(size=(len(piv),len(i)))*1e-4
  for k in [-1,*piv]:
   o=old_column(k,*rec);n=column(k,*rec);err=float(np.max(abs(o-n)));log(test='column',pivot=int(k),error=err);assert err<1e-10
  f=[lambda:old_eval(len(x),b[0],ij,piv,U,rec),lambda:evaluate(len(x),b[0],ij,piv,U,rec)];o,s=f[0]();n,t=f[1]();err=float(np.max(abs(o-n)));log(test='gradient_chunk',error=err,entries=s['entries']);assert err<1e-10
  times=[[],[]]
  for rep in range(reps):
   for k in ([0,1] if rep%2==0 else [1,0]):
    st=time.perf_counter();f[k]();times[k].append(time.perf_counter()-st)
  log(test='gradient_chunk_timing',seconds=times,medians=[float(np.median(v)) for v in times],speedup=float(np.median(times[0])/np.median(times[1])))
 else:
  f=[old_grad,new_grad];values=[]
  for k in range(2):
   st=time.perf_counter();o,g=f[k](els,x,**kw);log(test='warmup',engine=k,seconds=time.perf_counter()-st,E=o['E'],rank=o['eri_meta']['rank'],gradient=g.tolist(),residual=o['eri_meta']['max_residual'],pivots=o['eri_meta']['pivots']);values.append((o,g))
  times=[[],[]]
  for rep in range(reps):
   for k in ([0,1] if rep%2==0 else [1,0]):
    res.events.clear();st=time.perf_counter();o,g=f[k](els,x,**kw);dt=time.perf_counter()-st;times[k].append(dt);validate_gradient(o,g,x.shape,sum(Z[e] for e in els)-charge,specification('hf'));err=abs(o['E']-values[0][0]['E']);ge=float(np.max(abs(g-values[0][1])));log(test='native',engine=k,rep=rep,seconds=dt,E=o['E'],energy_error=err,gradient_error=ge,rank=o['eri_meta']['rank'],residual=o['eri_meta']['max_residual'],rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,gradient=g.tolist(),pivots=o['eri_meta']['pivots'],scf_residual=o['residual'],scf_control=o.get('scf_control'),gradient_control=o.get('eri_gradient_control'),phase_seconds=res.phase_times());assert err<1e-8 and ge<1e-7
  log(test='native_timing',seconds=times,medians=[float(np.median(v)) for v in times],speedup=float(np.median(times[0])/np.median(times[1])))
