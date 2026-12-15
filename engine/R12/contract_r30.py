"""R30 release-candidate evidence contracts. No changes to electronic equations."""
import math
import numpy as np
from contract_r28 import (parse as parse28, validate_electronic as electronic28,
    validate_gradient as gradient28, geometry, resource_plan, output_folder,
    archive_exports, frequency_status as frequency28, saddle_status as saddle28)
PROFILE='R30-local-v1'

def parse(p):
    d=parse28(p)
    d['standard_profile']=PROFILE
    # Audit only supports unscreened derivatives. The standard ENGRAD still
    # allows the explicitly experimental, bounded R20 derivative screening.
    return d

def validate_electronic(r,ne,model):
    e=electronic28(r,ne,model)
    if r['residual']<0 or r['S2']<-1e-10:raise RuntimeError('Negative SCF residual or spin norm')
    ledger=r['energy_ledger']
    if ledger.get('units')!='Eh':raise RuntimeError('Electronic ledger has invalid units')
    if model.get('dispersion')=='none' and ledger['terms']['dispersion']!=0:
        raise RuntimeError('Unexpected dispersion energy')
    if model.get('method')=='hf' and ledger['terms']['semilocal_xc']!=0:
        raise RuntimeError('Unexpected semilocal XC in HF')
    return e

def validate_gradient(r,g,shape,ne,model):
    validate_electronic(r,ne,model)
    required={'one_body_Pulay_and_nuclear','two_body','xc','solvent'}
    if model['method']=='lc-lda-pbec':required.add('long_range_exchange')
    if model.get('dispersion')!='none':required.add('dispersion')
    if set(r['gradient_components'])!=required:
        raise RuntimeError('Incomplete or unexpected analytic gradient component ledger')
    e,g=gradient28(r,g,shape,ne,model)
    if not math.isfinite(float(r['gradient_norm'])) or abs(float(r['gradient_norm'])-np.linalg.norm(g))>1e-10:
        raise RuntimeError('Reported gradient norm is inconsistent')
    return e,g

def spectrum_ok(c):
    try:
        w=np.asarray(c['eigenvalues'],float);f=np.asarray(c['frequencies_cm1'],float)
        if w.ndim!=1 or not len(w) or f.shape!=w.shape or not np.isfinite(w).all() or not np.isfinite(f).all():return False
        if c.get('vibrational_dimension')!=len(w):return False
        if not np.allclose(f,np.sign(w)*np.sqrt(abs(w))*5140.487,rtol=1e-9,atol=1e-6):return False
        if c.get('index')!=int(np.sum(w<0)) or c.get('near_zero')!=0:return False
        if c.get('kind') not in ('minimum','index1','higher_index','unconfirmed'):return False
        if c.get('stationary') and c['kind']!=('minimum' if c['index']==0 else 'index1' if c['index']==1 else 'higher_index'):return False
        return math.isfinite(float(c['gradient_norm'])) and c['gradient_norm']>=0
    except (KeyError,ValueError,TypeError,OverflowError):return False

def saddle_status(c,gtol,success=True):
    return saddle28(c,gtol,success) if spectrum_ok(c) else 'saddle_not_confirmed'

def frequency_status(c,gtol):
    if not spectrum_ok(c):return 'frequencies_inconclusive'
    if c.get('stationary') and c['gradient_norm']>gtol:return 'frequencies_inconclusive'
    return frequency28(c,gtol)

def minimum_status(c,gtol,success):
    if success and spectrum_ok(c) and c.get('stationary') and c['kind']=='minimum' and c['gradient_norm']<=gtol and c.get('certification')=='independent_numerical_hessian':return 'minimum_nuclear'
    return 'inconclusive'
