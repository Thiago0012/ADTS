"""Fit exploratory SASA coefficients to a supplied, fixed electrostatic protocol.
No automatic release or activation. Input rows contain area features and reference free energies.
"""
import json,argparse
from pathlib import Path
import numpy as np

def fit(records,elements):
    if len(set(elements))!=len(elements) or not elements:raise ValueError('Unique elements required')
    if len({r['id'] for r in records})!=len(records):raise ValueError('Duplicate solute ID')
    if any(r['split'] not in ('train','test') for r in records):raise ValueError('Explicit train/test split required')
    X=np.array([[r['area_by_element_A2'].get(e,0.) for e in elements] for r in records],float)
    if any(set(r['area_by_element_A2'])-set(elements) for r in records):raise ValueError('Unknown feature elements')
    y=np.array([r['experimental_kcal_mol'] for r in records]);base=np.array([r['electrostatic_transfer_kcal_mol'] for r in records]);train=np.array([r['split']=='train' for r in records]);test=~train
    if not np.isfinite(X).all() or np.any(X<0) or not np.isfinite(y).all() or not np.isfinite(base).all() or train.sum()<=len(elements) or not test.any():raise ValueError('Finite data, redundant training observations and held-out test required')
    if np.linalg.matrix_rank(X[train])!=len(elements):raise ValueError('Unidentifiable coefficients')
    gamma=np.linalg.lstsq(X[train],(y-base)[train],rcond=None)[0];pred=base+X@gamma
    def stats(mask):
        err=(pred-y)[mask];old=(base-y)[mask]
        return dict(n=int(mask.sum()),baseline_mae=float(np.mean(abs(old))),corrected_mae=float(np.mean(abs(err))),corrected_rmse=float(np.sqrt(np.mean(err**2))),corrected_bias=float(np.mean(err)))
    return dict(coefficients_kcal_mol_A2=dict(zip(elements,gamma.tolist())),condition=float(np.linalg.cond(X[train])),train=stats(train),test=stats(test),rows=[dict(id=r['id'],split=r['split'],experimental=float(a),baseline=float(b),prediction=float(c)) for r,a,b,c in zip(records,y,base,pred)],status='exploratory; not a released parameter set')

def main():
    p=argparse.ArgumentParser();p.add_argument('data');p.add_argument('output');a=p.parse_args();d=json.loads(Path(a.data).read_text());Path(a.output).write_text(json.dumps(fit(d['records'],d['elements']),indent=2,allow_nan=False))
if __name__=='__main__':main()
