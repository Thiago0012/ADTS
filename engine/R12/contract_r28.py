"""R28: fail-closed input, electronic evidence and output contract.
No change to the stationary-point algorithm or energy expressions.
"""
import bootstrap_r12
import math, os, json, hashlib, tempfile
from pathlib import Path
import numpy as np
from standard_r27 import parse as old_parse, NUCLEAR, saddle_status
from basis_r7 import basis, Z
from energy_r28 import specification
from energy_r23 import TERMS
from adts_el import MASS
from dispersion_r24 import TABLE
from grid_r18 import count

PROFILE='R28-local-v1'

def parse(p):
    d=old_parse(p); d['standard_profile']=PROFILE
    if d['backend']!='packed' or d['method'] not in ('hf','pbe','pbe0','lc-lda-pbec'):
        raise ValueError('Standard packed backend supports HF/PBE/PBE0/LC-LDA-PBEC only')
    ncpu=len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else os.cpu_count() or 1
    if d['threads']>ncpu:raise ValueError('Requested threads exceed CPU affinity')
    # Avoid silently consuming an inapplicable explicit electronic option.
    if d['method']=='hf' and d['unrestricted']:raise ValueError('HF selects spin occupations internally; unrestricted is an XC option')
    if d['method'] in ('pbe','pbe0') and d['mult']!=1 and not d['unrestricted']:
        raise ValueError('Open-shell DFT requires %scf unrestricted true')
    if d['method']!='pbe0' and d['ax']!=.25:raise ValueError('Custom ax is supported only for PBEh (PBE0 input)')
    if d['method']!='lc-lda-pbec' and d['omega']!=.3:raise ValueError('Custom omega requires LC-LDA-PBEC')
    b=basis(tuple(d['elements']),d['basis']); n=len(b[0]);l=int(b[1].sum(1).max())
    ne=sum(Z[e] for e in d['elements'])-d['charge'];na=(ne+d['mult']-1)//2
    if na>n:raise ValueError('Insufficient basis orbitals for requested electron/spin occupation')
    if l>2 and (d['task'] not in ('sp','plan') or d['dielectric'] is not None):
        raise ValueError('Analytic gradients and continuum require Cartesian s/p/d in this release')
    if d['task'] in NUCLEAR and len(d['elements'])<2:raise ValueError('Atomic system has no internal vibrational coordinates; use SP or ENGRAD')
    if d['method']=='lc-lda-pbec' and (n>40 or l>2 or d['dielectric'] is not None or d['mult']!=1 or d['unrestricted'] or d['fixed_pivots'] is not None):
        raise ValueError('LC domain: <=40 s/p/d AOs, restricted gas-phase singlet, no fixed-pivot anchor')
    if d['method']=='lc-lda-pbec' and not 1e-12<=d['chol_tol']<=1e-6:raise ValueError('LC Cholesky tolerance outside supported range')
    if d['dispersion']=='d2' and any(e not in TABLE for e in d['elements']):raise ValueError('D2 unsupported element')
    specification(d['method'],d['ax'],d['dispersion'],d['dispersion_s6'],d['dispersion_atm'],d['omega'])
    return d

def geometry(x,n):
    x=np.ascontiguousarray(x,dtype='<f8')
    if x.shape!=(n,3) or not np.isfinite(x).all():raise ValueError('Nonfinite or invalid nuclear geometry')
    if n>1:
        i,j=np.tril_indices(n,-1)
        if np.min(np.linalg.norm(x[i]-x[j],axis=1))<.35:raise ValueError('Near nuclear collision in electronic evaluation (<0.35 bohr)')
    return x

def validate_electronic(r,ne,model):
    e=float(r['E']); led=r['energy_ledger']; terms=led['terms'];
    if set(terms)!=set(TERMS):raise RuntimeError('Incomplete energy ledger')
    v=[float(t) for t in terms.values()]
    if not math.isfinite(e) or not all(map(math.isfinite,v)):raise RuntimeError('Nonfinite electronic energy ledger')
    if abs(math.fsum(v)-e)>max(1e-10,32*np.finfo(float).eps*math.fsum(map(abs,v))):raise RuntimeError('Energy ledger inconsistent with reported energy')
    if not math.isfinite(float(led['total'])) or abs(float(led['total'])-e)>1e-10 or led['model']!=model:raise RuntimeError('Electronic energy identity mismatch')
    if not math.isfinite(float(r['residual'])) or r['residual']>1.00001e-8:raise RuntimeError('SCF residual fails numerical contract')
    if not math.isfinite(float(r['density_trace'])) or abs(r['density_trace']-ne)>1e-6:raise RuntimeError('Electronic density electron-count mismatch')
    if not math.isfinite(float(r['S2'])):raise RuntimeError('Nonfinite spin diagnostic')
    return e

def validate_gradient(r,g,shape,ne,model):
    e=validate_electronic(r,ne,model);g=np.asarray(g,float)
    if g.shape!=shape or not np.isfinite(g).all():raise RuntimeError('Invalid gradient shape or values')
    parts=[np.asarray(v,float) for v in r['gradient_components'].values()]
    if not parts or any(v.shape!=shape or not np.isfinite(v).all() for v in parts):raise RuntimeError('Invalid gradient decomposition')
    if np.max(abs(np.sum(parts,axis=0)-g))>1e-10:raise RuntimeError('Gradient decomposition fails closure')
    return e,g

def resource_plan(pl,d):
    pl=dict(pl);M=pl['surface_points'];B=min(d['block'],M);N=pl['pairs'];n=pl['orbitals'];A=pl['atoms'];lim=pl['effective_memory_bytes']
    dense=8*(3*M*M+12*B*M) if M else 0
    pl['solvent_dense_work_bytes']=dense
    pl['solvent_cached_matrix_bytes']=8*M*M if M and d['solver']!='cg' and dense<=.4*lim else 0
    pl['solvent_solver_planned']=None if not M else ('dense' if d['solver']=='dense' or (d['solver']=='auto' and 24*M*M<.4*lim) else 'cg')
    pl['lr_additional_work_bytes']=8*(3*N*N+16*N*A*3+40*n*n) if d['method']=='lc-lda-pbec' else 0
    pl['lr_conservative_combined_bytes']=pl['eri_work_bytes']+pl['lr_additional_work_bytes'] if d['method']=='lc-lda-pbec' else 0
    # Keep historical per-phase checks, plus explicit dense and LR work; no aggregate RSS promise.
    keys=['eri_work_bytes','solvent_work_bytes','nonpolar_work_bytes','xc_work_bytes','ao_potential_work_bytes','lr_conservative_combined_bytes']
    if d['task']!='sp':keys+=['gradient_work_upper_bound_bytes','solvent_gradient_work_bytes']
    if pl['solvent_solver_planned']=='dense':keys+=['solvent_dense_work_bytes']
    errors=[k for k in keys if pl[k]>lim]
    if pl['solvent_potential_bytes']>.8*pl['free_disk_bytes']:errors.append('solvent_potential_disk')
    pl['plan_passed']=not errors;pl['plan_failures']=errors;pl['plan_scope']='estimated arrays by phase; not an RSS or wall-time guarantee; rank unknown'
    return pl

def frequency_status(c,gtol):
    w=np.asarray(c.get('eigenvalues',[]),float);f=np.asarray(c.get('frequencies_cm1',[]),float)
    if c.get('certification')!='independent_numerical_hessian' or not len(w) or w.shape!=f.shape or not np.isfinite(w).all() or not np.isfinite(f).all():return 'frequencies_inconclusive'
    if c.get('near_zero')!=0:return 'frequencies_inconclusive'
    if c.get('stationary'):return c['kind']+'_nuclear'
    if c.get('gradient_norm',math.inf)>gtol:return 'frequencies_computed_nonstationary'
    return 'frequencies_inconclusive'

def output_folder(inp,flat=False,explicit=None):
    inp=Path(inp).resolve();p=Path(explicit).absolute() if explicit else inp.parent if flat else inp.parent/(inp.stem+'.adts')
    if p.is_symlink() or any(a.is_symlink() for a in p.parents):raise ValueError('Symlink output directory rejected')
    if p.exists() and not p.is_dir():raise ValueError('Output path is not a directory')
    return p.resolve()

def archive_exports(folder,stem,suffixes,session):
    dest=folder/(stem+'.logs')/'previous_exports'/session
    for s in tuple(suffixes)+('.summary.json',):
        if s=='.out':continue
        p=folder/(stem+s)
        if p.exists():
            dest.mkdir(parents=True,exist_ok=True);p.rename(dest/p.name)
    return dest
