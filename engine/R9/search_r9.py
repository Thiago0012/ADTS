"""Endpoint and multi-structure search on one declared PES. No external electronic engine.
Finite-budget discovery, not exhaustive; nuclear/IRC evidence separate from electronic state.
"""
import bootstrap
import hashlib,json,itertools,argparse,sys,time,os
from pathlib import Path
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import minimize
from saddle_reference import Oracle,refine
from input_r7 import read_xyz,write_xyz,parse
from gradient_r9 import gradient
from engine_r9 import scf
from resources_r7 import Resources,available
from paths_r7 import align,distance
from idpp_r9 import gen
from adts_el import MASS
K=627.509474

def dump(p,d):
 p=Path(p);t=p.with_suffix(p.suffix+'.tmp');t.write_text(json.dumps(d,indent=2,allow_nan=False,default=lambda v:v.tolist() if isinstance(v,np.ndarray) else v.item() if isinstance(v,np.generic) else str(v)));os.replace(t,p)
def ident(d):return hashlib.sha256(json.dumps(d,sort_keys=True,default=str).encode()).hexdigest()
class OracleEG:
 def __init__(self,els,settings,root,budget):
  self.els=els;self.root=Path(root);self.root.mkdir(parents=True,exist_ok=True);self.cache=self.root/'checkpoint';self.cache.mkdir(exist_ok=True);self.cfg=dict(settings);self.res=self.cfg.pop('res');self.budget=budget;self.calls=0;self.reused=0
  code={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for base in [bootstrap.ROOT,bootstrap.ROOT.parent/'R7_base',bootstrap.ROOT.parent/'ADTS_Motor_Integrado_v0.18',bootstrap.ROOT.parent/'ADTS_Motor_Integrado_v0.18'/'ADTS_Motor_Independente_v0.17'] for p in sorted(base.glob('*.py'))}
  self.pid=ident(dict(elements=els,config=self.cfg,code=code));self.memo={}
 def eg(self,x):
  x=np.ascontiguousarray(x,dtype='<f8');k=hashlib.sha256(self.pid.encode()+x.tobytes()).hexdigest();p=self.cache/(k+'.json')
  if k in self.memo:return self.memo[k]
  if p.exists():
   a=json.loads(p.read_text());ck=a.pop('checksum');
   if ck!=ident(a) or a['key']!=k or a['protocol']!=self.pid or not np.array_equal(a['x'],x):raise RuntimeError('Invalid checkpoint')
   e,g=a['E'],np.array(a['g']);self.reused+=1
  else:
   if self.calls>=self.budget:raise RuntimeError('New evaluation budget exhausted')
   self.calls+=1;out,g=gradient(self.els,x,res=self.res,**self.cfg);e=out['E'];a=dict(key=k,protocol=self.pid,x=x.tolist(),E=e,g=g.tolist(),electronic=out)
   if not np.isfinite(e) or not np.isfinite(g).all():raise RuntimeError('Nonfinite energy/gradient')
   dump(p,dict(a,checksum=ident(a)))
   with (self.root/'evaluations.out').open('a') as f:f.write(f'{self.calls} E {e:.12f} gradient {np.linalg.norm(g):.8e}\n')
  self.memo[k]=(e,g);return e,g

def chart(x,m):
 s=np.repeat(np.sqrt(m),3);y=x-np.average(x,axis=0,weights=m);T=np.column_stack([np.tile(v,len(x)) for v in np.eye(3)]+[np.cross(v,y).ravel() for v in np.eye(3)]);V=null_space((s[:,None]*T).T,rcond=1e-9);return V/s[:,None],V,s

def hessian(o,x,Q,h):
 H=np.column_stack([Q.T@(o.eg(x+h*v.reshape(x.shape))[1]-o.eg(x-h*v.reshape(x.shape))[1]).ravel()/(2*h) for v in Q.T]);asym=np.max(abs(H-H.T));return (H+H.T)/2,float(asym)
def classify(o,x,m,gtol=1e-5,h=.003,ctol=1e-6):
 e,g=o.eg(x);Q,V,s=chart(x,m);H,a=hessian(o,x,Q,h);H2,b=hessian(o,x,Q,h/2);w,U=np.linalg.eigh(H2);err=np.linalg.norm(H-H2,2);cut=max(ctol,2*err,2*a,2*b);neg=int(np.sum(w<-cut));near=int(np.sum(abs(w)<=cut));stationary=bool(np.linalg.norm(g)<=gtol and near==0);kind=('minimum' if neg==0 else 'index1' if neg==1 else 'higher_index') if stationary else 'unconfirmed'
 return dict(E=e,gradient_norm=float(np.linalg.norm(g)),index=neg,near_zero=near,eigenvalues=w.tolist(),frequencies_cm1=(np.sign(w)*np.sqrt(abs(w))*5140.487).tolist(),hessian_step_error=float(err),asymmetry=max(a,b),threshold=float(cut),stationary=stationary,kind=kind), (Q@U[:,0]).reshape(x.shape)
def optimize(o,x,m,gtol=1e-5,maxiter=100):
 x=np.asarray(x);initial_norm=float(np.linalg.norm(o.eg(x)[1]));
 if initial_norm<=gtol*.5:return x.copy(),dict(success=True,message='Initial full gradient already converged',iterations=0)
 Q,_,_=chart(x,m);geom=lambda q:x+(Q@q).reshape(x.shape)
 def fun(q):e,g=o.eg(geom(q));return e,Q.T@g.ravel()
 r=minimize(fun,np.zeros(Q.shape[1]),jac=True,method='L-BFGS-B',options=dict(maxiter=maxiter,gtol=gtol*.05,ftol=1e-15,maxls=25));return geom(r.x),dict(success=bool(r.success),message=str(r.message),iterations=int(r.nit))
def saddle(o,x,m,gtol=1e-5,maxiter=30):
 Q,_,_=chart(x,m);geom=lambda q:x+(Q@q).reshape(x.shape)
 def g(q):return Q.T@o.eg(geom(q))[1].ravel()
 def H(q):return hessian(o,geom(q),Q,.003)[0]
 if Q.shape[1]<2:raise ValueError('Scalar search not implemented in R9; use previous scalar wrapper')
 r=refine(Oracle(g,H),np.zeros(Q.shape[1]),rho=.15,maxiter=maxiter,gtol=gtol*.05,ctol=1e-6,maxdist=3.);return geom(np.array(r['x'])),r

def same(x,c,y,d):
 r,ma=distance(x,y);return bool(r<=.03 and ma<=.08 and abs(c['E']-d['E'])*K<=.10)

def branch(o,x,c,mode,m,sign,step=.12,gtol=1e-5,maxiter=100):
 """Mass-weighted normalized steepest descent with monotonic Heun steps and endpoint polish."""
 q=x+sign*.06*mode;E,g=o.eg(q);path=[dict(x=q.tolist(),E=E)];s=np.repeat(np.sqrt(m),3)
 if E>=c['E']:return dict(status='not_downhill',sign=sign,path=path)
 def direction(z):
  E,g=o.eg(z);Q,V,s=chart(z,m);p=V@(V.T@(g.ravel()/s));norm=np.linalg.norm(p);return E,g,-(p/s).reshape(z.shape)/max(norm,1e-30)
 h_next=step
 for it in range(maxiter):
  E,g,d=direction(q)
  if np.linalg.norm(g)<max(gtol,2e-4):break
  h=h_next;accepted=False
  for k in range(12):
   y=q+h*d;ey,gy,dy=direction(y);z=q+h*(d+dy)/2;ez,gz=o.eg(z)
   # Corrector difference is a local integration error indicator, not rigorous global bound.
   err=np.linalg.norm(s*(z-y).ravel())
   if ez<E and err<=.15*h and np.dot(s*d.ravel(),s*dy.ravel())>.5:accepted=True;break
   h*=.5
  if not accepted:break
  q=z;h_next=min(step,h*1.5 if err<.05*h else h);path.append(dict(x=q.tolist(),E=ez,step=h,local_error=float(err)))
 before=q.copy();g_before=float(np.linalg.norm(o.eg(before)[1]));q,info=optimize(o,q,m,gtol,maxiter);cc,_=classify(o,q,m,gtol);polish_drift=distance(before,q)
 return dict(status='minimum_recovered' if cc['kind']=='minimum' and cc['E']<c['E'] and g_before<.002 and polish_drift[1]<.10 else 'inconclusive',sign=sign,x=q.tolist(),classification=cc,path=path,optimizer=info,descent_step=step,pre_polish_gradient=g_before,polish_drift_A=polish_drift)

def rank_graph(nodes,edges,start,end,max_paths=10000):
 """Enumerate simple paths, preserving parallel TS; report truncation; electronic bottleneck only."""
 out=[];truncated=False;visited=0
 def dfs(u,seen,route,bottleneck):
  nonlocal truncated,visited
  visited+=1
  if len(out)>=max_paths or visited>max_paths*100:truncated=True;return
  if u==end:
   out.append(dict(nodes=seen,edges=route,max_TS_E=bottleneck,barrier_kcal=(bottleneck-nodes[start]['E'])*K));return
  for k,e in enumerate(edges):
   if u not in e['ends']:continue
   v=e['ends'][1] if e['ends'][0]==u else e['ends'][0]
   if v in seen:continue
   dfs(v,seen+[v],route+[k],max(bottleneck,e['E']))
 dfs(start,[start],[],-np.inf);out.sort(key=lambda p:p['max_TS_E']);return dict(paths=out,truncated=truncated,lowest=out[0] if out else None,highest_sampled=out[-1] if out else None)

def search(o,structures,m,root,images=7,candidates=3,gtol=1e-5,maxiter=100,memory=(),pair_list=None):
 root=Path(root);result=dict(protocol_id=o.pid,elements=o.els,mode='pair' if len(structures)==2 else 'multi',endpoints=[],pairs=[],nodes=[],edges=[],status='inconclusive',warning='Nuclear verification and numerical mass-weighted descent; no electronic stability or global path completeness asserted.')
 def save():result.update(new_evaluations=o.calls,reused=o.reused);dump(root/'search.json',result)
 for label,x in structures:
  e,g=o.eg(x);y,info=optimize(o,x,m,gtol,maxiter);c,_=classify(o,y,m,gtol);drift=distance(x,y);record=dict(label=label,original_E=e,original_gradient=float(np.linalg.norm(g)),x=y.tolist(),classification=c,optimizer=info,drift_A=drift);result['endpoints'].append(record);write_xyz(root/(label+'_opt.xyz'),o.els,y,c['kind']);save()
 for a,b in (pair_list if pair_list is not None else itertools.combinations(range(len(structures)),2)):
  A,B=result['endpoints'][a],result['endpoints'][b];pair=dict(endpoints=[a,b],status='inconclusive',candidates=[]);result['pairs'].append(pair);x=np.array(A['x']);y=align(x,np.array(B['x']))
  if A['classification']['kind']!='minimum' or B['classification']['kind']!='minimum':pair['status']='endpoint_not_minimum';save();continue
  if A['drift_A'][1]>.5 or B['drift_A'][1]>.5:pair['status']='endpoint_identity_requires_review';save();continue
  if same(x,A['classification'],y,B['classification']):pair['status']='collapsed_to_same_minimum';save();continue
  paths,_=gen(x,y,images);pool=[]
  for j,path in enumerate(paths):
   for i,im in enumerate(path[1:-1],1):pool.append((f'pair{j}_{i}',np.array(im['x'])))
  pool.extend((f'linear_{i}',(1-t)*x+t*y) for i,t in enumerate(np.linspace(0,1,images)[1:-1],1));pool.extend(memory)
  scores=[]
  for label,z in pool:
   if any(distance(z,old[2])[0]<.005 for old in scores):continue
   ij=np.triu_indices(len(z),1)
   if np.min(np.linalg.norm(z[ij[0]]-z[ij[1]],axis=1))<.6:continue
   e,g=o.eg(z);scores.append((label,e,z,float(np.linalg.norm(g))))
  pair['sampled']=[dict(source=l,E=e,gradient_norm=g,x=z.tolist()) for l,e,z,g in scores];save()
  # High-energy candidate, closest to midpoint (separate geometry criterion), low-force candidate.
  # More candidates may be requested; do not screen solely by low energy.
  if not scores:pair['status']='no_geometric_proposal';save();continue
  mid=(x+y)/2;order=[max(scores,key=lambda t:t[1]),min(scores,key=lambda t:distance(mid,t[2])[0]),min(scores,key=lambda t:t[3])];order+=sorted(scores,key=lambda t:-t[1]);selected=[]
  for item in order:
   if any(item[0]==old[0] for old in selected):continue
   selected.append(item)
   if len(selected)>=candidates:break
  for l,e,z,g in selected:
   r=dict(source=l,initial_E=e,initial_gradient=g);pair['candidates'].append(r);save();q,info=saddle(o,z,m,gtol,maxiter);c,mode=classify(o,q,m,gtol);r.update(x=q.tolist(),classification=c,refiner=info);write_xyz(root/f'pair{a}_{b}_{len(pair["candidates"])}.xyz',o.els,q,c['kind']);save()
   if c['kind']!='index1':continue
   branches=[];r['branches']=branches
   for st in (.12,.06):
    for sign in (-1,1):
     branches.append(branch(o,q,c,mode,m,sign,st,gtol,maxiter));save()
   ok=all(br['status']=='minimum_recovered' for br in branches) and all(same(np.array(branches[k]['x']),branches[k]['classification'],np.array(branches[k+2]['x']),branches[k+2]['classification']) for k in range(2));r['step_agreement']=bool(ok)
   if not ok:save();continue
   ends=[];nodes=result['nodes'];n_before=len(nodes)
   for br in branches[:2]:
    matches=[i for i,n in enumerate(nodes) if all(same(np.array(br['x']),br['classification'],np.array(member['x']),member) for member in (n.get('members') or [n]))]
    if len(matches)>1:break
    if not matches:nodes.append(dict(x=br['x'],E=br['classification']['E'],members=[]));matches=[len(nodes)-1]
    ends.append(matches[0])
   if len(ends)!=2 or ends[0]==ends[1]:del nodes[n_before:];save();continue
   for ni,br in zip(ends,branches[:2]):nodes[ni].setdefault('members',[]).append(dict(x=br['x'],E=br['classification']['E']))
   if not any(sorted(ed['ends'])==sorted(ends) and distance(q,np.array(ed['x']))[0]<.015 and abs(c['E']-ed['E'])*K<.05 for ed in result['edges']):result['edges'].append(dict(ends=ends,E=c['E'],x=q.tolist(),source=[a,b,l],status='nuclear_path_step_agreement'))
   match=(same(np.array(branches[0]['x']),branches[0]['classification'],x,A['classification']) and same(np.array(branches[1]['x']),branches[1]['classification'],y,B['classification'])) or (same(np.array(branches[1]['x']),branches[1]['classification'],x,A['classification']) and same(np.array(branches[0]['x']),branches[0]['classification'],y,B['classification']));r['connects_requested_endpoints']=bool(match)
   if match:pair['status']='requested_nuclear_connection';save()
  verified=[(i,c['classification']['E']) for i,c in enumerate(pair['candidates']) if c.get('connects_requested_endpoints')]
  pair['verified_direct_rank']=sorted(verified,key=lambda t:t[1]);save()
 result['rankings']=[dict(start=a,end=b,**rank_graph(result['nodes'],result['edges'],a,b)) for a,b in itertools.combinations(range(len(result['nodes'])),2)];result['status']='nuclear_network' if result['edges'] else 'no_confirmed_connection';save();return result

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('input',help='Native R7 .inp SP defining electronic protocol');p.add_argument('structures',nargs='+');p.add_argument('--memory',nargs='*',default=[]);p.add_argument('--fixed-atom-order',action='store_true',required=True);p.add_argument('--out',required=True);p.add_argument('--images',type=int,default=7);p.add_argument('--candidates',type=int,default=3);p.add_argument('--maxiter',type=int,default=100);p.add_argument('--resume',action='store_true');a=p.parse_args()
 if len(a.structures)<2 or a.images<3 or a.candidates<1 or a.maxiter<1:raise ValueError('Invalid search settings')
 d=parse(a.input);root=Path(a.out);root.mkdir(exist_ok=True,parents=True);lock=root/'RUN.lock';fd=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY);os.close(fd)
 try:
  if not a.resume and any(p.name!='RUN.lock' for p in root.iterdir()):raise ValueError('Use new directory or --resume')
  if d['task']!='sp' or d['backend']!='packed' or d['method'] not in ('hf','pbe','pbe0') or d['dispersion_s6'] is not None:raise ValueError('R9 search requires native SP packed HF/PBE/PBE0, no D2')
  els=d['elements'];st=[];mem=[]
  for k,f in enumerate(a.structures+a.memory):
   e,x=read_xyz(f)
   if e!=els:raise ValueError('Atom order mismatch')
   (st if k<len(a.structures) else mem).append((f'input{k:03}',x))
  masses=np.array(d['masses'] if d['masses'] is not None else [MASS[e] for e in els]);res=Resources(d['memory_mib'],root/'scratch',d['block']);res.limit=min(res.limit,int(.8*available()));kw=dict(charge=d['charge'],mult=d['mult'],name=d['basis'],method=d['method'],grid=tuple(d['grid']),ax=d['ax'],omega=d['omega'],unrestricted=d['unrestricted'],dielectric=d['dielectric'],surface_n=d['surface_n'],chol_tol=d['chol_tol'],solver=d['solver'],maxiter=d['maxiter'],res=res)
  from numba import set_num_threads
  from threadpoolctl import threadpool_limits
  set_num_threads(d['threads']);o=OracleEG(els,kw,root,d['budget']);job=ident(dict(protocol=o.pid,files=[hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in a.structures+a.memory],n_structures=len(st),images=a.images,candidates=a.candidates,maxiter=a.maxiter,gtol=d['gtol'],masses=masses.tolist()))
  if a.resume and (not (root/'job.json').exists() or json.loads((root/'job.json').read_text())['job']!=job):raise ValueError('Resume identity mismatch')
  dump(root/'job.json',dict(job=job,protocol=o.pid,settings=d,structures=a.structures,memory=a.memory))
  with threadpool_limits(limits=d['threads']):r=search(o,st,masses,root,a.images,a.candidates,d['gtol'],a.maxiter,mem)
  print(r['status'],o.calls,'evaluations');return 0 if r['edges'] else 2
 except Exception as ex:
  import traceback;traceback.print_exc();dump(root/'failure.json',dict(error=repr(ex),status='incomplete'));return 2
 finally:lock.unlink(missing_ok=True)
if __name__=='__main__':sys.exit(main())
