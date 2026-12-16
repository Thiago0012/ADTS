"""Explicit candidate dispatch; LC deliberately retains R26."""
from energy_r28 import scf as base_scf,gradient as base_gradient,specification

def scf(els,x,charge=0,mult=1,name='sto-3g',method='hf',**kw):
    if method!='lc-lda-pbec':kw['eri_backend']='r312'
    return base_scf(els,x,charge,mult,name,method,**kw)

def gradient(els,x,charge=0,mult=1,name='sto-3g',method='pbe0',**kw):
    if method!='lc-lda-pbec':kw['eri_backend']='r312'
    return base_gradient(els,x,charge,mult,name,method,**kw)
