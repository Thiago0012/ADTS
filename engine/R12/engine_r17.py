"""R7 SCF variant: packed ERIs, blocked quadrature, scalable smooth continuum. Original R5 unchanged."""
import numpy as np
from scipy.linalg import eigh
from basis_r7 import basis,Z
from packed_eri_r12 import decompose
from adjoint_r12 import emit
from grid_r17 import BlockGrid
from scf_control_r17 import project_guess
import time
from solvent_r16 import SolvationField as BlockField
from resources_r7 import Resources
def occupations(elements,charge,mult,n):
 if not isinstance(charge,int) or not isinstance(mult,int) or mult<1:raise ValueError('Integer charge/multiplicity required')
 ne=sum(Z[e] for e in elements)-charge;na=(ne+mult-1)//2;nb=ne-na
 if ne<=0 or na-nb!=mult-1 or nb<0 or na>n:raise ValueError('Incompatible electron count or multiplicity')
 return na,nb
class DIIS:
 def __init__(self):self.fs=[];self.es=[]
 def add(self,f,e):
  self.fs.append(f.copy());self.es.append(e.ravel().copy());self.fs=self.fs[-8:];self.es=self.es[-8:]
  if len(self.fs)<2:return f
  E=np.array(self.es);B=E@E.T;B/=max(np.max(abs(B)),1e-30);n=len(B);A=np.zeros((n+1,n+1));A[:n,:n]=B+1e-12*np.eye(n);A[-1,:n]=A[:n,-1]=-1;rhs=np.zeros(n+1);rhs[-1]=-1
  try:c=np.linalg.solve(A,rhs)[:-1]
  except np.linalg.LinAlgError:return f
  if np.max(abs(c))>100:return f
  return np.einsum('i,ijkm->jkm',c,np.array(self.fs))
def scf(elements,x,charge=0,mult=1,name='sto-3g',method='hf',maxiter=160,grid=(45,14,28),details=False,screen=1e-10,eri='packed',chol_tol=1e-8,dielectric=None,surface_n=74,solvent_model="smooth",initial_density=None,omega=.3,ax=.25,unrestricted=False,ghost=None,res=None,solver='auto',radii=None,fast=False,surface_scheme='fibonacci',surface_width=.25,surface_gamma=0.,nonpolar=None,scf_mode="adaptive",grid_cache=True,orbital_seed=None,on_orbitals=None):
 if scf_mode not in ("adaptive","legacy"):raise ValueError("Invalid SCF mode")
 elements=tuple(elements);x=np.asarray(x,float).reshape(-1,3);b=basis(elements,name);ghost=np.zeros(len(elements),bool) if ghost is None else np.asarray(ghost,bool)
 if ghost.shape!=(len(elements),) or np.all(ghost):raise ValueError('Invalid ghost center mask')
 if dielectric is not None and np.max(np.sum(b[1],axis=1))>2:raise ValueError('Continuum for f/g shells not yet validated')
 if dielectric is not None and np.any(ghost):raise ValueError('Ghost continuum unsupported')
 na,nb=occupations(tuple(e for i,e in enumerate(elements) if not ghost[i]),charge,mult,len(b[0]))
 if method not in ('hf','mp2','lda','pbe','pbe0','lc-lda-pbec'):raise ValueError('Unknown method')
 if method!='hf' and mult!=1 and not (unrestricted and method in ('pbe','pbe0','lc-lda-pbec')):raise ValueError('Open shells require unrestricted PBE/PBE0/LC or HF')
 if unrestricted and method not in ('pbe','pbe0','lc-lda-pbec'):raise ValueError('Unrestricted XC only PBE/PBE0/LC')
 if maxiter<1:raise ValueError('Positive SCF iteration limit required')
 meta={}
 if not 0<=ax<=1 or not np.isfinite(omega) or omega<=0:raise ValueError('Invalid hybrid parameters')
 if dielectric is not None and method=='mp2':raise ValueError('Solvent MP2 not implemented')
 if method=='mp2':raise ValueError('R7 uses HF/DFT; historical MP2 remains in R5')
 if eri!='packed':raise ValueError('R7 uses packed Cholesky')
 if method=='lc-lda-pbec':raise ValueError('R7 LR packed factors not yet implemented; use R5 for LC')
 if res is None:res=Resources()
 if len(x)!=len(elements) or not np.isfinite(x).all():raise ValueError('Invalid geometry')
 z=np.array([Z[e] for e in elements],float);z[ghost]=0.;i,j=np.triu_indices(len(x),1);dd=np.linalg.norm(x[i]-x[j],axis=1)
 if np.any(dd<.35):raise ValueError('Nuclear collision')
 S,h,g,meta=decompose(x,z,b,res,chol_tol,fast);En=float(np.sum(z[i]*z[j]/dd));gex=None
 s,U=eigh(S)
 if s[0]<1e-8:raise ValueError('Near-linear overlap dependency')
 X=(U/np.sqrt(s))@U.T
 def diag(F,n):
  eps,C=eigh(X.T@F@X);C=X@C;return eps,C,C[:,:n]@C[:,:n].T
 ea,ca,pa=diag(h,na);eb,cb,pb=diag(h,nb);P=np.array([pa,pb]) if initial_density is None else np.array(initial_density, float);diis=DIIS();last=np.inf
 core=P.copy();guess="explicit" if initial_density is not None else "core";quality=None
 if orbital_seed is not None and initial_density is None and scf_mode=="adaptive":
  try:P,quality=project_guess(x,S,b,orbital_seed,(na,nb));guess="projected"
  except (ValueError,np.linalg.LinAlgError) as ex:emit(res,"SCF_GUESS_REJECTED",reason=str(ex))
 emit(res,"SCF_GUESS",kind=guess,projection_min=quality,overlap_min=float(s[0]))
 if P.shape!=(2,len(S),len(S)) or not np.isfinite(P).all() or np.max(abs(P-P.transpose(0,2,1)))>1e-9 or max(abs(np.sum(P[k]*S)-n) for k,n in enumerate((na,nb)))>1e-6:raise ValueError("Invalid initial density")
 if method in ('lda','pbe','pbe0','lc-lda-pbec'):
  if mult!=1 and not unrestricted:raise ValueError('Restricted DFT requires singlet')
  xc=BlockGrid(elements,x,b,grid,method,omega,ax,unrestricted,res,cache=grid_cache,accelerated=scf_mode=="adaptive")
 elif method not in ('hf','mp2'):raise ValueError('Unknown method')
 if initial_density is not None and method!='hf' and not unrestricted and np.linalg.norm(P[0]-P[1])>1e-10:raise ValueError('Restricted method requires equal spin densities')
 if method=='mp2' and mult!=1:raise ValueError('MP2 restricted only')
 field=None;solv_meta=None;solv_energy=0.
 if details:
  # The actual rank is now known. Check disk for adjoints plus solvent before SCF.
  res.disk(meta['factor_bytes']+(8*len(elements)*surface_n*meta['npair'] if dielectric is not None else 0))
 if dielectric is not None:
  if solvent_model!='smooth':raise ValueError('R7 smooth continuum only')
  field=BlockField(elements,x,b,z,dielectric,surface_n,res,solver,radii,surface_scheme,surface_width,surface_gamma,nonpolar)
 timings=dict(jk_s=0.,xc_s=0.,solvent_s=0.,fock_calls=0)
 def fock(P):
  nonlocal solv_meta,solv_energy
  D=P.sum(axis=0);t=time.perf_counter();J,K=g.jk(P,method in ('hf','pbe0'));timings['jk_s']+=time.perf_counter()-t;timings['fock_calls']+=1
  if method in ('lda','pbe','pbe0','lc-lda-pbec'):
   t=time.perf_counter();exc,V,nint=xc.compute(P if unrestricted else D);timings["xc_s"]+=time.perf_counter()-t;F=h+J+V if unrestricted else np.array([h+J+V,h+J+V]);E=np.sum(D*h)+.5*np.sum(D*J)+exc+En
   if method in ('pbe0','lc-lda-pbec'):
    factor=ax;F-=factor*K;E-=.5*factor*np.sum(P*K)
  else:
   F=h+J-K;E=np.sum(D*h)+.5*np.sum(D*J)-.5*np.sum(P*K)+En;nint=None
  if field is not None:
   t=time.perf_counter();solv_energy,Vsol,solv_meta=field.compute(D);timings["solvent_s"]+=time.perf_counter()-t;F=F+Vsol;E+=solv_energy
  return F,float(E),nint
 emit(res,"SCF_BEGIN",maxiter=maxiter)
 history=[];fallback=False;phase_it=0;resets=0
 try:
  for it in range(1,maxiter+1):
   phase_it+=1
   F,E,nint=fock(P);err=np.array([X.T@(f@p@S-S@p@f)@X for f,p in zip(F,P)]);r=np.linalg.norm(err)
   if not np.isfinite(E) or not np.isfinite(r):raise RuntimeError('Nonfinite SCF result')
   emit(res,"SCF_ITERATION",iteration=it,E_Eh=E,residual=float(r),delta_E_Eh=float(E-last) if np.isfinite(last) else None)
   if abs(E-last)<1e-10 and r<1e-8:break
   history.append(float(r))
   # The warm guess can be wrong: spend only a bounded part of the budget on it.
   if guess=="projected" and not fallback and phase_it>=max(6,min(16,maxiter//3)) and r>1e-6 and (phase_it>=maxiter//2 or r>=0.8*min(history[-6:-1])):
    P=core.copy();diis=DIIS();last=np.inf;phase_it=0;history=[];fallback=True;emit(res,"SCF_COLD_FALLBACK",iteration=it);continue
   warm=guess=="projected" and not fallback
   start_diis=1 if warm else 3
   bad=scf_mode=="adaptive" and not fallback and phase_it>3 and len(history)>=2 and r>max(1e-3,4*history[-2]) and resets<3
   if bad:
    diis=DIIS();resets+=1;emit(res,"SCF_DIIS_RESET",iteration=it,residual=float(r))
   Fd=diis.add(F,err) if phase_it>=start_diis and not bad else F
   ea,ca,pa=diag(Fd[0],na);eb,cb,pb=diag(Fd[1],nb);Pn=np.array([pa,pb])
   damp=.5 if bad else (.25 if not warm and phase_it<=3 else 0.)
   P=damp*P+(1-damp)*Pn if damp else Pn;last=E
  else:raise RuntimeError(f'SCF failed residual={r:.3e}, E={E:.12f}')
  ea,ca,pa=diag(F[0],na);eb,cb,pb=diag(F[1],nb)
  update_error=float(np.linalg.norm(P-np.array([pa,pb])))
  if update_error>1e-5:raise RuntimeError('SCF solution fails Aufbau update')
  spin=(na-nb)/2;S2=spin*(spin+1)+nb-np.linalg.norm(ca[:,:na].T@S@cb[:,:nb])**2;ec=0.
  out=dict(E=E+ec,SCF_E=E,correlation=ec,norb=len(S),electrons=na+nb,na=na,nb=nb,iterations=it,residual=float(r),S2=float(S2),overlap_min=float(s[0]),density_trace=float(np.sum(P.sum(axis=0)*S)),grid_electrons=nint,method=method,basis=name,eri=eri,eri_meta=meta,dielectric=dielectric,solvation_electrostatic=solv_meta["electrostatic_energy"] if solv_meta else 0.,solvation_nonpolar=solv_meta["nonpolar_area_energy"] if solv_meta else 0.,solvent_meta=solv_meta)
  if method!='hf' and not unrestricted and np.linalg.norm(P[0]-P[1])>1e-7:raise RuntimeError('Restricted solution lost spin symmetry')
  out.update(ghost_centers=np.flatnonzero(ghost).tolist(),unrestricted=unrestricted,omega=omega if method=='lc-lda-pbec' else None,exact_exchange=ax if method=='pbe0' else None)
  out['scf_control']=dict(mode=scf_mode,guess=guess,projection_min=quality,cold_fallback=fallback,diis_resets=resets,energy_tol=1e-10,residual_tol=1e-8,orbital_gaps_Eh=[float(e[n]-e[n-1]) if 0<n<len(e) else None for e,n in zip((ea,eb),(na,nb))],aufbau_density_update_norm=update_error,delta_energy_Eh=float(E-last),timings=timings,grid_cache=xc.stats() if method!='hf' else None)
  if any(v is not None and v<.05 for v in out['scf_control']['orbital_gaps_Eh']):emit(res,'SCF_SMALL_GAP_WARNING',gap_Eh=out['scf_control']['orbital_gaps_Eh'],note='Convergence does not establish electronic stability; compare independent guesses')
  if method!='hf':
   xc.release();emit(res,'XC_CACHE_SUMMARY',**out['scf_control']['grid_cache'])
  emit(res,'SCF_CONTROL_SUMMARY',**out['scf_control'])
  if on_orbitals is not None:on_orbitals(x,(ca,cb),(na,nb))
  emit(res,'SCF_CONVERGED',E_Eh=out['E'],iterations=it,residual=float(r),S2=float(S2))
 except BaseException:
  if field is not None:field.close()
  g.close();raise
 if not details:
  if field is not None:field.close()
  g.close()
 return (out,dict(xc=xc if method in ('lda','pbe','pbe0','lc-lda-pbec') else None,gex=gex,field=field,P=P,F=F,C=(ca,cb),eps=(ea,eb),S=S,h=h,g=g,En=En)) if details else out
