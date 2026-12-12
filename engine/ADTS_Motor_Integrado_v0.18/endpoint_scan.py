import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['NUMBA_NUM_THREADS']='1'
import sys,json,time,hashlib
from pathlib import Path
import numpy as np
from scipy.optimize import root, minimize_scalar
D=Path(__file__).resolve().parent;sys.path.insert(0,str(D/'ADTS_Motor_Independente_v0.17'))
from semiempirical_r4 import scf_valence
from adts_el import vib_basis
from basis_data import Z
K=627.509474;A=.529177210903
rows={r['name']:r for r in json.load(open(D/'inputs.json')) if r['name'][-1]!='T'}
radii={'H':.31,'O':.66,'Si':1.11};mass={'H':1.007825,'O':15.994915,'Si':27.976927}
def align(x,y,m):
 a=np.average(x,axis=0,weights=m);b=np.average(y,axis=0,weights=m);x0=x-a;y0=y-b;u,_,vt=np.linalg.svd((y0*m[:,None]).T@x0);r=u@np.diag([1,1,np.linalg.det(u@vt)])@vt;return y0@r+a
results={};seeds=[]
for key in ['C_TS1','C_TS2','P14_TS1','P14_TS2']:
 t0=time.monotonic();r=rows[key+'_R'];p=rows[key+'_P'];el=r['el'];assert el==p['el'];x=np.array(r['x']);m=np.array([mass[e] for e in el]);y=align(x,np.array(p['x']),m);mid=(x+y)/2;v=(y-x).ravel();norm=np.linalg.norm(v);u=v/norm
 # secondary direction derived from the strongest changing bond contact, orthogonal to the path and rigid motions
 a,b=np.triu_indices(len(x),1);rr=np.linalg.norm(x[a]-x[b],axis=1)*A;rp=np.linalg.norm(y[a]-y[b],axis=1)*A;s=np.array([1.15*(radii[el[i]]+radii[el[j]]) for i,j in zip(a,b)]);score=abs(1/(1+(rr/s)**6)-1/(1+(rp/s)**6));order=np.argsort(-score);B=vib_basis(el,mid);Q=np.linalg.qr(B)[0];w=None
 for k in order:
  i,j=a[k],b[k];g=np.zeros_like(x);g[i]=(mid[i]-mid[j])/np.linalg.norm(mid[i]-mid[j]);g[j]=-g[i];d=Q@(Q.T@g.ravel());d-=u*(u@d)
  if np.linalg.norm(d)>1e-6:w=d/np.linalg.norm(d);break
 cache={};calls=[0]
 def geom(q):return mid+(u*q[0]+w*q[1]).reshape(x.shape)
 def Egeom(z):
  k=np.ascontiguousarray(z).tobytes()
  if k not in cache:
   calls[0]+=1;cache[k]=scf_valence(el,z,-1,1)['E']
  return cache[k]
 def e(q):return Egeom(geom(q))
 def g(q,h=.002):return np.array([(e(q+v)-e(q-v))/(2*h) for v in np.eye(2)*h])
 def H(q,h=.006):return np.column_stack([(g(q+v)-g(q-v))/(2*h) for v in np.eye(2)*h])
 rec=dict(active_pair=[int(i+1),int(j+1)],path_norm_bohr=norm,scan=[],attempts=[])
 for t in np.linspace(0,1,13):
  q=np.array([(t-.5)*norm,0.]);
  try:rec['scan'].append(dict(t=float(t),E=e(q)))
  except Exception as ex:rec['scan'].append(dict(t=float(t),error=str(ex)))
 # all initial seeds determined by endpoints and semi energies, not TS geometry
 ok=[z for z in rec['scan'] if 'E' in z and .01<z['t']<.99];ok.sort(key=lambda z:-z['E']);best=None
 for z in ok[:2]:
  q0=np.array([(z['t']-.5)*norm,0.]);
  try:
   from saddle_reference import refine,Oracle
   ref=refine(Oracle(g,H),q0,rho=.2,maxiter=12,gtol=1e-5,ctol=1e-5,maxdist=.8);q=np.array(ref['x']);h=H(q);eig=np.linalg.eigvalsh((h+h.T)/2);rec['attempts'].append(dict(refiner=ref,E=e(q),eigenvalues=eig.tolist()))
   if ref['status']=='saddle' and abs(q[0])<norm*.55 and abs(q[1])<.8:best=q;break
  except Exception as ex:rec['attempts'].append(dict(error=str(ex)))
 if best is None:best=np.array([(ok[0]['t']-.5)*norm,0.]) if ok else np.zeros(2);kind='scan_seed_not_stationary'
 else:kind='reduced_saddle_only'
 z=geom(best);h=.002;gg=[]
 try:
  for v0 in np.eye(x.size)*h:gg.append((Egeom(z+v0.reshape(x.shape))-Egeom(z-v0.reshape(x.shape)))/(2*h))
  gg=np.array(gg);rec['semi_full_gradient_norm']=float(np.linalg.norm(gg));rec['semi_perp_gradient_norm']=float(np.linalg.norm(gg-u*(u@gg)-w*(w@gg)))
 except Exception as ex:rec['gradient_error']=str(ex)
 rec.update(seed_kind=kind,q=best.tolist(),seed_E=e(best),calls=calls[0],seconds=time.monotonic()-t0)
 path=D/'inputs'/f'{key}_seed.xyz';path.write_text(f'{len(el)}\n{key} {kind} endpoint-only CNDO-G\n'+''.join(f'{e0} '+ ' '.join(f'{a:.12f}' for a in xx*A)+'\n' for e0,xx in zip(el,z)))
 seeds.append(dict(name=key+'_seed',el=el,x=z.tolist(),kind=kind,seed_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),u=u.tolist(),w=w.tolist()))
 results[key]=rec;(D/'endpoint_scan_results.json').write_text(json.dumps(results,indent=2));(D/'endpoint_seeds.json').write_text(json.dumps(seeds,indent=2));print(key,kind,rec['calls'],rec.get('semi_full_gradient_norm'),rec['seconds'],flush=True)
