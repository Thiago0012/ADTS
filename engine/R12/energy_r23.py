"""Additive electronic energy ledger, independent of any external quantum package.
All terms are signed Hartree; exact exchange and semilocal XC are already weighted.
"""
import math
import numpy as np
TERMS = ('one_electron','coulomb','nuclear_repulsion','exact_exchange','semilocal_xc','dispersion','solvation')

def model(method, ax=.25):
    if method not in ('hf','pbe','pbe0') or not math.isfinite(ax) or not 0 <= ax <= 1:
        raise ValueError('R23 supports HF/PBE/PBE0 global exchange only')
    fraction = 1. if method == 'hf' else ax if method == 'pbe0' else 0.
    label = ('PBEh(alpha='+format(ax,'.17g')+')') if method == 'pbe0' and ax != .25 else method.upper()
    return dict(schema='adts-energy-v1', label=label, method=method, exact_exchange_fraction=fraction,
                dispersion='none', range_separation='none', own_method='not_implemented')

def ledger(terms, total, spec):
    if set(terms) != set(TERMS):
        raise ValueError('Missing or extra additive term')
    v = {k:float(terms[k]) for k in TERMS}; total=float(total)
    if not all(math.isfinite(q) for q in (*v.values(),total)):
        raise ValueError('Nonfinite energy component')
    if v['dispersion'] != 0: raise ValueError('Dispersion not implemented in R23')
    recomposed=math.fsum(v.values()); residual=recomposed-total
    tolerance=max(1e-10, 32*np.finfo(float).eps*math.fsum(abs(x) for x in v.values()))
    if abs(residual)>tolerance: raise RuntimeError('Energy ledger fails closure')
    return dict(model=spec, units='Eh', terms=v, total=total, recomposed=recomposed,
                closure_error=residual, closure_tolerance=tolerance,
                scope='signed additive SCF energy; not a physical accuracy certificate')
