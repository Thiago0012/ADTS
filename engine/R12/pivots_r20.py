"""Explicit local representation. Never auto-change pivots within a fixed protocol."""
import hashlib,json
import numpy as np
from basis_r7 import basis

def basis_id(elements,name):
    h=hashlib.sha256(json.dumps([list(elements),name],separators=(',',':')).encode())
    for a in basis(tuple(elements),name):
        a=np.ascontiguousarray(a);h.update(str((a.shape,a.dtype.str)).encode());h.update(a.tobytes())
    return h.hexdigest()

def anchor(elements,name,x,meta):
    return dict(schema='ADTS-R20-pivots-1',elements=list(elements),basis=name,basis_sha256=basis_id(elements,name),geometry_bohr=np.asarray(x).tolist(),pivots=meta['pivots'],rank=meta['rank'],anchor_residual=meta['max_residual'],anchor_tolerance=meta['tolerance'],note='Indices in lower-triangular AO pair order; residual revalidated at every geometry. Not a reuse of integral values.')

def validate(v,e,ba):
    if v.get('schema')!='ADTS-R20-pivots-1' or v.get('basis_sha256')!=basis_id(e,ba) or v.get('elements')!=list(e):raise ValueError('Incompatible pivot anchor/basis or atom order')
    p=v.get('pivots');n=len(basis(tuple(e),ba)[0]);N=n*(n+1)//2
    if not isinstance(p,list) or not p or v.get('rank')!=len(p) or any(type(i)!=int or i<0 or i>=N for i in p) or len(set(p))!=len(p):raise ValueError('Invalid pivot anchor indices')
    return p
