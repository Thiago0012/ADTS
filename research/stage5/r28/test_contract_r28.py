import sys,math,json,tempfile
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(sys.argv[1])/'R12'))
from contract_r28 import parse,geometry,validate_electronic,validate_gradient,resource_plan,frequency_status,archive_exports,output_folder
from energy_r27 import specification
from run_r28 import check_outputs,OUTPUT_SUFFIXES
from copy import deepcopy
checks={}
def reject(label,fn):
 try:fn()
 except (ValueError,RuntimeError,OSError):checks[label]=True
 else:raise AssertionError(label+' not rejected')
with tempfile.TemporaryDirectory() as tmp:
 p=Path(tmp)/'test.inp';base='! HF STO-3G ENGRAD\n* xyz 0 1\nH 0 0 0\nH 0 0 .8\n*\n'
 def get(s):p.write_text(s);return parse(p)
 checks['valid_HF']=get(base)['standard_profile']=='R28-local-v1'
 reject('unsupported_method',lambda:get(base.replace('HF','LDA')))
 reject('ignored_ax',lambda:get(base+'%scf\n ax .4\nend\n'))
 reject('ignored_omega',lambda:get(base+'%scf\n omega .4\nend\n'))
 reject('atom_frequency',lambda:get('! HF STO-3G FREQ\n* xyz 0 2\nH 0 0 0\n*\n'))
 reject('too_many_electrons',lambda:get(base.replace('0 1','-4 1')))
 reject('radical_RDFT',lambda:get('! PBE0 STO-3G ENGRAD\n* xyz 0 2\nO 0 0 0\nH 1 0 0\n*\n'))
 checks['open_shell_DFT']=get('! PBE0 STO-3G ENGRAD\n%scf\n unrestricted true\nend\n* xyz 0 2\nO 0 0 0\nH 1 0 0\n*\n')['unrestricted']
 reject('invalid_LC_tol',lambda:get(base.replace('HF','LC-LDA-PBEC')+'%scf\n chol_tol 1e-5\nend\n'))
 reject('LC_optimization',lambda:get(base.replace('HF','LC-LDA-PBEC').replace('ENGRAD','OPTTS')))
 reject('geometry_collision',lambda:geometry([[0,0,0],[0,0,.1]],2))
 reject('geometry_nan',lambda:geometry([[0,0,float('nan')]],1))
 reject('geometry_shape',lambda:geometry([0,0,1],1))
 spec=specification('hf');led=dict(terms={'one_electron':-1.,'coulomb':.2,'nuclear_repulsion':.2,'exact_exchange':-.2,'semilocal_xc':0.,'dispersion':0.,'solvation':0.},total=-.8,model=spec)
 r=dict(E=-.8,residual=1e-10,density_trace=2.,S2=0.,energy_ledger=led,gradient_components={'one':[[1,0,0],[-1,0,0]],'two':[[0,1,0],[0,-1,0]]});g=np.array([[1,1,0],[-1,-1,0.]])
 checks['valid_ledger_and_gradient']=validate_gradient(r,g,(2,3),2,spec)[0]==-.8
 for label,change in [('bad_energy',{'E':-.9}),('bad_trace',{'density_trace':1.}),('bad_residual',{'residual':1e-5}),('bad_spin',{'S2':float('nan')})]:reject(label,lambda:validate_electronic(dict(r,**change),2,spec))
 reject('bad_gradient_sum',lambda:validate_gradient(r,g+1,(2,3),2,spec))
 reject('bad_gradient_shape',lambda:validate_gradient(r,g.ravel(),(2,3),2,spec))
 reject('bad_gradient_nan',lambda:validate_gradient(r,g*np.nan,(2,3),2,spec))
 c=dict(certification='independent_numerical_hessian',eigenvalues=[.1],frequencies_cm1=[1625.],near_zero=0,stationary=False,gradient_norm=.02)
 checks['nonstationary_frequency']=frequency_status(c,1e-5)=='frequencies_computed_nonstationary'
 checks['ambiguous_frequency']=frequency_status(dict(c,near_zero=1),1e-5)=='frequencies_inconclusive'
 checks['missing_frequency']=frequency_status(dict(c,frequencies_cm1=[]),1e-5)=='frequencies_inconclusive'
 checks['stationary_minimum']=frequency_status(dict(c,stationary=True,kind='minimum',gradient_norm=0.),1e-5)=='minimum_nuclear'
 d=get(base);folder=output_folder(p);folder.mkdir();checks['separate_folder']=folder==p.parent/'test.adts';(folder/'test.final.xyz').write_text('old');(folder/'test.freq').write_text('old');(folder/'test.out').write_text('live')
 archive=archive_exports(folder,'test',OUTPUT_SUFFIXES,'s1');checks['stale_exports_archived']=(archive/'test.final.xyz').exists() and (archive/'test.freq').exists() and not (folder/'test.final.xyz').exists() and (folder/'test.out').exists()
 reject('existing_output',lambda:check_outputs(folder,'test',d['files'],False))
 link=p.parent/'linked';link.symlink_to(folder,target_is_directory=True);reject('output_symlink',lambda:output_folder(p,explicit=link))
 # Plan thresholds tested with fabricated sizes only; real PLAN also tested separately.
 pl=dict(surface_points=200,atoms=2,pairs=3,orbitals=2,effective_memory_bytes=100,eri_work_bytes=1,solvent_work_bytes=1,nonpolar_work_bytes=0,xc_work_bytes=0,ao_potential_work_bytes=1,gradient_work_upper_bound_bytes=1,solvent_gradient_work_bytes=1,solvent_potential_bytes=0,free_disk_bytes=1000)
 checks['dense_plan_reject']=not resource_plan(pl,dict(d,solver='dense'))['plan_passed']
 checks['cg_plan_accept']=resource_plan(pl,dict(d,solver='cg'))['plan_passed']
assert all(checks.values()),checks
print(json.dumps(dict(checks=checks,total=len(checks),passed=sum(checks.values())),indent=2))
