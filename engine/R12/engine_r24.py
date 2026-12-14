"""Native R23 electronic engine plus optional geometry-only correction."""
from engine_r23 import scf as base_scf
from dispersion_r24 import specification,evaluate,corrected

def scf(elements,x,charge=0,mult=1,name='sto-3g',method='hf',*,dispersion='none',dispersion_s6=None,dispersion_atm=False,**kw):
    spec=specification(method,kw.get('ax',.25),dispersion,dispersion_s6,dispersion_atm)
    if dispersion!='none' and kw.get('ghost') is not None:raise ValueError('Dispersion with ghosts not supported')
    e,_=evaluate(elements,x,spec)
    r=base_scf(elements,x,charge,mult,name,method,**kw)
    if kw.get('details',False):return corrected(r[0],spec,e),r[1]
    return corrected(r,spec,e)
