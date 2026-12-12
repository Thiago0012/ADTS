"""Real collinear UHF orbital Hessian including RHF->UHF instability."""
import numpy as np
from scipy.linalg import eigh,expm
from engine import scf
from engine_r4 import scf as scf_restart

def orbital_hessian(out,d):
 if out['method']!='hf' or out['eri']!='dense' or out['dielectric'] is not None:raise ValueError('Real gas HF dense only')
 P=d['P'];C=d['C'];eps=d['eps'];g=d['g'];nocc=(out['na'],out['nb']);n=out['norb'];idx=[(s,a,i) for s in range(2) for a in range(nocc[s],n) for i in range(nocc[s])];m=len(idx)
 if m>350:raise MemoryError('Orbital Hessian pilot budget')
 H=np.zeros((m,m))
 for k,(s,a,i) in enumerate(idx):
  dp=np.zeros_like(P);v=C[s][:,a];o=C[s][:,i];dp[s]=np.outer(v,o)+np.outer(o,v);J=np.einsum('pqrs,rs->pq',g,dp.sum(axis=0),optimize=True);K=np.einsum('prqs,ars->apq',g,dp,optimize=True);df=J-K
  for j,(t,b,l) in enumerate(idx):H[j,k]=2*(C[t][:,b]@df[t]@C[t][:,l]+((eps[t][b]-eps[t][l]) if j==k else 0.))
 asym=float(np.max(abs(H-H.T))) if m else 0.;return (H+H.T)/2,idx,asym

def rotate(d,idx,v,step,nocc):
 C=d['C'];K=np.zeros((2,len(C[0]),len(C[0])))
 for (s,a,i),w in zip(idx,v):K[s,a,i]=w*step;K[s,i,a]=-w*step
 return np.array([(c@expm(k))[:,:n]@(c@expm(k))[:,:n].T for c,k,n in zip(C,K,nocc)])

def determinant_energy(d,P):
 D=P.sum(axis=0);g=d['g'];J=np.einsum('pqrs,rs->pq',g,D,optimize=True);K=np.einsum('prqs,ars->apq',g,P,optimize=True);return float(np.sum(D*d['h'])+.5*np.sum(D*J)-.5*np.sum(P*K)+d['En'])

def analyze(els,x,charge=0,mult=1,name='sto-3g',follow=False):
 out,d=scf(els,x,charge,mult,name,'hf',details=True);H,idx,asym=orbital_hessian(out,d);w,V=eigh(H);nocc=(out['na'],out['nb']);res=dict(initial=out,orbital_eigenvalues=w.tolist(),asymmetry=asym,stable_real_collinear=bool(not len(w) or w[0]>1e-6),spin_contamination=out['S2']-((mult-1)/2)*((mult+1)/2))
 if len(w):
  t=.001;v=V[:,0];curv=(determinant_energy(d,rotate(d,idx,v,t,nocc))+determinant_energy(d,rotate(d,idx,v,-t,nocc))-2*determinant_energy(d,d['P']))/t**2;res['curvature_fd']=curv;res['curvature_error']=abs(curv-w[0])
 if follow and len(w) and w[0]<-1e-6:
  trials=[]
  for step in (.15,.4,.8):
   try:
    o2,d2=scf_restart(els,x,charge,mult,name,'hf',details=True,initial_density=rotate(d,idx,V[:,0],step,nocc));h2,_,_=orbital_hessian(o2,d2);w2=np.linalg.eigvalsh(h2);trials.append(dict(E=o2['E'],S2=o2['S2'],min_curvature=float(w2[0]),step=step))
   except Exception as e:trials.append(dict(step=step,error=str(e)))
  res['trials']=trials;valid=[t for t in trials if 'E' in t and t['E']<out['E']-1e-8 and t['min_curvature']>1e-6];res['lower_stable_solution']=min(valid,key=lambda t:t['E']) if valid else None
 return res
