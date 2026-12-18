"""R7 SCF variant: packed ERIs, blocked quadrature, scalable smooth continuum. Original R5 unchanged."""
import numpy as np
from energy_r23 import model, ledger
from scipy.linalg import eigh
from basis_r7 import basis,Z
from packed_eri_r20 import decompose
from adjoint_r12 import emit
from grid_r18 import BlockGrid
from orbital_r18 import minimize as orbital_minimize, stability as orbital_stability
from transport_r18 import project_guess
import time
from solvent_r28 import SolvationField as BlockField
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
def scf(elements,x,charge=0,mult=1,name='sto-3g',method='hf',maxiter=160,grid=(45,14,28),details=False,screen=1e-10,eri='packed',chol_tol=1e-8,dielectric=None,surface_n=74,solvent_model="smooth",initial_density=None,omega=.3,ax=.25,unrestricted=False,ghost=None,res=None,solver='auto',radii=None,fast=False,surface_scheme='fibonacci',surface_width=.25,surface_gamma=0.,nonpolar=None,scf_mode="adaptive",grid_cache=True,orbital_seed=None,on_orbitals=None,stability_check=False, fixed_pivots=None, adjoint_mode="reverse", derivative_budget=0.,eri_backend="r30",scf_residual_tol=1e-8,overlap_driver=None):
 if not 0.<scf_residual_tol<=1.e-8:raise ValueError("invalid SCF residual threshold")
 if scf_mode not in ("adaptive","legacy","secondorder"):raise ValueError("Invalid SCF mode")
 elements=tuple(elements);x=np.asarray(x,float).reshape(-1,3);b=basis(elements,name);ghost=np.zeros(len(elements),bool) if ghost is None else np.asarray(ghost,bool)
 if surface_scheme=='sc02':
  if (method!='hf' or name!='sto-3g' or mult!=1 or unrestricted or dielectric!=78.4
      or overlap_driver!='evd' or surface_n not in (110,194,350,590,974) or orbital_seed is not None):
   raise ValueError('SC02-G experimental HF/STO-3G singlet Water EVD, explicit supported grid, cold only')
 if ghost.shape!=(len(elements),) or np.all(ghost):raise ValueError('Invalid ghost center mask')
 if dielectric is not None and np.max(np.sum(b[1],axis=1))>2:raise ValueError('Continuum for f/g shells not yet validated')
 if dielectric is not None and np.any(ghost):raise ValueError('Ghost continuum unsupported')
 na,nb=occupations(tuple(e for i,e in enumerate(elements) if not ghost[i]),charge,mult,len(b[0]))
 if method not in ('hf','mp2','lda','pbe','pbe0','lc-lda-pbec'):raise ValueError('Unknown method')
 if method!='hf' and mult!=1 and not (unrestricted and method in ('pbe','pbe0','lc-lda-pbec')):raise ValueError('Open shells require unrestricted PBE/PBE0/LC or HF')
 if unrestricted and method not in ('pbe','pbe0','lc-lda-pbec'):raise ValueError('Unrestricted XC only PBE/PBE0/LC')
 if maxiter<1:raise ValueError('Positive SCF iteration limit required')
 meta={}
 spec=model(method,ax)
 if not 0<=ax<=1 or not np.isfinite(omega) or omega<=0:raise ValueError('Invalid hybrid parameters')
 if dielectric is not None and method=='mp2':raise ValueError('Solvent MP2 not implemented')
 if method=='mp2':raise ValueError('R7 uses HF/DFT; historical MP2 remains in R5')
 if eri!='packed':raise ValueError('R7 uses packed Cholesky')
 if method=='lc-lda-pbec':raise ValueError('R7 LR packed factors not yet implemented; use R5 for LC')
 if res is None:res=Resources()
 if len(x)!=len(elements) or not np.isfinite(x).all():raise ValueError('Invalid geometry')
 z=np.array([Z[e] for e in elements],float);z[ghost]=0.;i,j=np.triu_indices(len(x),1);dd=np.linalg.norm(x[i]-x[j],axis=1)
 if np.any(dd<.35):raise ValueError('Nuclear collision')
 if surface_scheme=='sc02':
  from solv_sc02 import plan
  plan(elements,x,b,surface_n,res)
 if eri_backend=="r30":
  S,h,g,meta=decompose(x,z,b,res,chol_tol,fast,fixed_pivots)
 elif eri_backend=="r312":
  from eri_kernel_r312 import column as eri_column
  S,h,g,meta=decompose(x,z,b,res,chol_tol,fast,fixed_pivots,column_fn=eri_column,kernel_name="hermite_boys_scratch_r312")
 else:raise ValueError('Unknown internal ERI backend')
 En=float(np.sum(z[i]*z[j]/dd));gex=None
 if overlap_driver is None:
  s,U=eigh(S)
  if s[0]<1e-8:raise ValueError('Near-linear overlap dependency')
  X=(U/np.sqrt(s))@U.T
 else:
  from core_r315 import orthogonalize,audit
  try:s,X,metric=orthogonalize(S,overlap_driver)
  except BaseException:
   g.close();raise
  emit(res,'OVERLAP_METRIC',**metric)
 def diag(F,n):
  eps,C=eigh(X.T@F@X);C=X@C;return eps,C,C[:,:n]@C[:,:n].T
 ea,ca,pa=diag(h,na);eb,cb,pb=diag(h,nb);P=np.array([pa,pb]) if initial_density is None else np.array(initial_density, float);diis=DIIS();last=np.inf
 core=P.copy();guess="explicit" if initial_density is not None else "core";quality=None;transport_kind=None;transport_reason=None
 if orbital_seed is not None and initial_density is None and scf_mode!="legacy":
  try:P,quality,transport_kind,transport_reason=project_guess(x,S,b,orbital_seed,(na,nb));guess="projected"
  except (ValueError,np.linalg.LinAlgError) as ex:emit(res,"SCF_GUESS_REJECTED",reason=str(ex))
 seed_density=P.copy() if guess=="projected" else None
 emit(res,"SCF_GUESS",kind=guess,projection_min=quality,transport_kind=transport_kind,transport_reason=transport_reason,overlap_min=float(s[0]))
 if P.shape!=(2,len(S),len(S)) or not np.isfinite(P).all() or np.max(abs(P-P.transpose(0,2,1)))>1e-9 or max(abs(np.sum(P[k]*S)-n) for k,n in enumerate((na,nb)))>1e-6:raise ValueError("Invalid initial density")
 if method in ('lda','pbe','pbe0','lc-lda-pbec'):
  if mult!=1 and not unrestricted:raise ValueError('Restricted DFT requires singlet')
  xc=BlockGrid(elements,x,b,grid,method,omega,ax,unrestricted,res,cache=grid_cache,accelerated=scf_mode!="legacy")
 elif method not in ('hf','mp2'):raise ValueError('Unknown method')
 if initial_density is not None and method!='hf' and not unrestricted and np.linalg.norm(P[0]-P[1])>1e-10:raise ValueError('Restricted method requires equal spin densities')
 if method=='mp2' and mult!=1:raise ValueError('MP2 restricted only')
 field=None;solv_meta=None;solv_energy=0.
 if details:
  # The actual rank is now known. Check disk for adjoints plus solvent before SCF.
  res.disk(meta['factor_bytes']+(8*len(elements)*surface_n*meta['npair'] if dielectric is not None else 0))
 if dielectric is not None:
  if solvent_model!='smooth':raise ValueError('R7 smooth continuum only')
  constructor=BlockField
  if surface_scheme=='sc02':
   from solv_sc02 import Field as constructor
  try:field=constructor(elements,x,b,z,dielectric,surface_n,res,solver,radii,surface_scheme,surface_width,surface_gamma,nonpolar)
  except BaseException:
   g.close();raise
 timings=dict(jk_s=0.,xc_s=0.,solvent_s=0.,fock_calls=0)
 terms=None
 def fock(P,stability_spin=False):
  nonlocal solv_meta,solv_energy,terms
  D=P.sum(axis=0);t=time.perf_counter();J,K=g.jk(P,method in ('hf','pbe0'));timings['jk_s']+=time.perf_counter()-t;timings['fock_calls']+=1
  ex=0.;exc=0.
  if method in ('lda','pbe','pbe0','lc-lda-pbec'):
   t=time.perf_counter();use_spin=unrestricted or stability_spin;exc,V,nint=xc.compute(P if use_spin else D);timings["xc_s"]+=time.perf_counter()-t;F=h+J+V if use_spin else np.array([h+J+V,h+J+V]);E=np.sum(D*h)+.5*np.sum(D*J)+exc+En
   if method in ('pbe0','lc-lda-pbec'):
    factor=ax;F-=factor*K;ex=-.5*factor*np.sum(P*K);E+=ex
  else:
   F=h+J-K;ex=-.5*np.sum(P*K);E=np.sum(D*h)+.5*np.sum(D*J)+ex+En;nint=None
  if field is not None:
   t=time.perf_counter();solv_energy,Vsol,solv_meta=field.compute(D);timings["solvent_s"]+=time.perf_counter()-t;F=F+Vsol;E+=solv_energy
  terms=dict(one_electron=np.sum(D*h),coulomb=.5*np.sum(D*J),nuclear_repulsion=En,exact_exchange=ex,semilocal_xc=exc,dispersion=0.,solvation=solv_energy)
  return F,float(E),nint
 emit(res,"SCF_BEGIN",maxiter=maxiter)
 history=[];fallback=False;phase_it=0;resets=0;trust_history=[];trust_used=False;stability_result=None
 try:
  for it in range(1,maxiter+1):
   phase_it+=1
   F,E,nint=fock(P);err=np.array([X.T@(f@p@S-S@p@f)@X for f,p in zip(F,P)]);r=np.linalg.norm(err)
   if not np.isfinite(E) or not np.isfinite(r):raise RuntimeError('Nonfinite SCF result')
   emit(res,"SCF_ITERATION",iteration=it,E_Eh=E,residual=float(r),delta_E_Eh=float(E-last) if np.isfinite(last) else None)
   if abs(E-last)<1e-10 and r<scf_residual_tol:break
   history.append(float(r))
   # Start on the idempotent occupied subspace, not a damped fractional density.
   stalled=phase_it>=12 and len(history)>=8 and r>1e-6 and min(history[-4:])>.8*min(history[-8:-4])
   if scf_mode!="legacy" and not trust_used and (scf_mode=="secondorder" or stalled):
    restricted=na==nb and not unrestricted and np.linalg.norm(P[0]-P[1])<1e-8
    # Use current natural occupied space (even if damped), not a discontinuous Fock reoccupation.
    pp=[]
    for p0,n0 in zip(P,(na,nb)):
     _,u0=eigh(X.T@S@p0@S@X);c0=X@u0[:,-n0:] if n0 else X[:,:0];pp.append(c0@c0.T)
    P,trust_history=orbital_minimize(np.array(pp),S,X,(na,nb),fock,restricted,lambda st,**v:emit(res,st,**v),maxsteps=min(32,maxiter-it),max_fock=min(160,max(8,4*(maxiter-it))))
    trust_used=True;diis=DIIS();last=np.inf;phase_it=0;history=[];continue
   # The warm guess can be wrong: spend only a bounded part of the budget on it.
   if guess=="projected" and not fallback and phase_it>=max(6,min(16,maxiter//3)) and r>1e-6 and (phase_it>=maxiter//2 or r>=0.8*min(history[-6:-1])):
    P=core.copy();diis=DIIS();last=np.inf;phase_it=0;history=[];fallback=True;emit(res,"SCF_COLD_FALLBACK",iteration=it);continue
   warm=guess=="projected" and not fallback
   start_diis=1 if warm else 3
   bad=scf_mode!="legacy" and not fallback and phase_it>3 and len(history)>=2 and r>max(1e-3,4*history[-2]) and resets<3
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
  out['scf_control']=dict(mode=scf_mode,guess=guess,projection_min=quality,transport_kind=transport_kind,transport_reason=transport_reason,cold_fallback=fallback,diis_resets=resets,energy_tol=1e-10,residual_tol=1e-8,orbital_gaps_Eh=[float(e[n]-e[n-1]) if 0<n<len(e) else None for e,n in zip((ea,eb),(na,nb))],aufbau_density_update_norm=update_error,delta_energy_Eh=float(E-last),timings=timings,grid_cache=xc.stats() if method!='hf' else None)
  if any(v is not None and v<.05 for v in out['scf_control']['orbital_gaps_Eh']):emit(res,'SCF_SMALL_GAP_WARNING',gap_Eh=out['scf_control']['orbital_gaps_Eh'],note='Convergence does not establish electronic stability; compare independent guesses')
  out['scf_control']['convergence_fock_calls']=timings['fock_calls']
  if overlap_driver is not None:
   out['scf_control'].update(residual_tol=scf_residual_tol,metric=metric,
      electronic_audit=audit(S,X,P,F,(ca,cb),(ea,eb),(na,nb),err))
  if stability_check:
   # Restricted DFT: check the spin-polarized continuation at the same density.
   # Only use it for external stability if the energy and Fock agree at the reference.
   restrict_stab=method!='hf' and not unrestricted
   if restrict_stab:
    xc.spin=True
    try:
     Fs,Es,_=fock(P,True)
     if abs(Es-E)<=1e-8 and np.max(abs(Fs-F))<=1e-7:
      stability_result=orbital_stability(P,S,X,Fs,(na,nb),lambda p:fock(p,True),False)
      stability_result['spin_extension_energy_difference_Eh']=float(Es-E)
     else:stability_result=None
    finally:xc.spin=False
    if stability_result is None:
     stability_result=orbital_stability(P,S,X,F,(na,nb),fock,True)
     stability_result['warning']='Spin extension did not match restricted reference; only restricted rotations tested'
   else:stability_result=orbital_stability(P,S,X,F,(na,nb),fock,False)
   # Restore stateful solvent / XC values at the converged density.
   F,Echeck,nint=fock(P)
   if abs(Echeck-E)>1e-9:raise RuntimeError('State restoration after stability check failed')
   emit(res,'SCF_STABILITY',**stability_result)
  out['energy_ledger']=ledger(terms,out['E'],spec)
  out['scf_control'].update(trust_region_used=trust_used,trust_history=trust_history,stability=stability_result)
  if seed_density is not None:
   similarity=[float(np.trace(p@S@q@S)/n) if n else 1. for p,q,n in zip(P,seed_density,(na,nb))]
   out['scf_control']['occupied_overlap_fraction']=similarity
   if min(similarity)<.95:emit(res,'SCF_ROOT_CONTINUITY_WARNING',occupied_overlap_fraction=similarity,note='Check independent guesses; root identity not established')
  out['scf_control']['stability_fock_calls']=timings['fock_calls']-out['scf_control']['convergence_fock_calls']
  if method!='hf':
   out['scf_control']['grid_cache']=xc.stats()
   xc.release();emit(res,'XC_CACHE_SUMMARY',**out['scf_control']['grid_cache'])
  emit(res,'SCF_CONTROL_SUMMARY',**out['scf_control'])
  if on_orbitals is not None and (stability_result is None or stability_result['status'] not in ('UNSTABLE','INCONCLUSIVE')):on_orbitals(x,(ca,cb),(na,nb))
  emit(res,'SCF_CONVERGED',E_Eh=out['E'],iterations=it,residual=float(r),S2=float(S2))
 except BaseException:
  if field is not None:field.close()
  g.close();raise
 if not details:
  if field is not None:field.close()
  g.close()
 return (out,dict(xc=xc if method in ('lda','pbe','pbe0','lc-lda-pbec') else None,gex=gex,field=field,P=P,F=F,C=(ca,cb),eps=(ea,eb),S=S,h=h,g=g,En=En)) if details else out
