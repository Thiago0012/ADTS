"""Geometry-only dispersion with explicit provenance. D2 native baseline; D3 optional API.
All coordinates in bohr; energies in Eh; derivatives in Eh/bohr. No silent fallback.
"""
import importlib.metadata
import math
import numpy as np
from basis_r7 import Z
from dispersion_r5 import d2, TABLE
from energy_r23 import model, TERMS


def specification(method,ax=.25,dispersion='none',dispersion_s6=None,dispersion_atm=False):
    spec=model(method,ax)
    if dispersion not in ('none','d2','d3zero','d3bj'):
        raise ValueError('Unknown dispersion: choose none, d2, d3zero, d3bj')
    if dispersion=='none':
        if dispersion_s6 is not None or dispersion_atm:raise ValueError('Dispersion parameters require explicit dispersion model')
        return spec
    if method=='pbe0' and ax!=.25:raise ValueError('No published dispersion parameters for custom PBEh')
    if dispersion=='d2':
        if method!='pbe' or dispersion_atm:raise ValueError('Native D2 baseline restricted to PBE, pairwise only')
        if dispersion_s6 is not None and dispersion_s6!=.75:raise ValueError('PBE-D2 baseline requires s6=0.75')
        meta=dict(kind='D2',backend='native historical ADTS D2',s6=.75,atm=False,reference='10.1002/jcc.20495')
    else:
        if dispersion_s6 is not None:raise ValueError('D3 uses published method-specific parameters, not D2 s6')
        try:
            from dftd3.interface import ZeroDampingParam,RationalDampingParam,DispersionModel
            version=importlib.metadata.version('dftd3')
        except (ImportError,importlib.metadata.PackageNotFoundError) as exc:
            raise RuntimeError('D3 unavailable: install optional dftd3 library; no fallback to D2') from exc
        meta=dict(kind=dispersion,backend='simple-dftd3',version=version,parameter_method=method,atm=bool(dispersion_atm),reference='10.1063/1.3382344')
        # Fail before electronic work if parameter set is absent.
        (ZeroDampingParam if dispersion=='d3zero' else RationalDampingParam)(method=method,atm=bool(dispersion_atm))
    spec.update(schema='adts-energy-v2',label=spec['label']+'-'+('D2' if dispersion=='d2' else 'D3(0)' if dispersion=='d3zero' else 'D3(BJ)'),dispersion=meta)
    return spec


def evaluate(els,x,spec):
    x=np.asarray(x,dtype=float)
    if x.shape!=(len(els),3) or not np.isfinite(x).all():raise ValueError('Invalid dispersion geometry')
    meta=spec['dispersion']
    if meta=='none':return 0.,np.zeros_like(x)
    if meta['kind']=='D2':
        if any(e not in TABLE for e in els):raise ValueError('D2 unsupported element')
        e,g=d2(els,x,meta['s6'])
    else:
        from dftd3.interface import DispersionModel,ZeroDampingParam,RationalDampingParam
        p=(ZeroDampingParam if meta['kind']=='d3zero' else RationalDampingParam)(method=meta['parameter_method'],atm=meta['atm'])
        d=DispersionModel(np.array([Z[a] for a in els],dtype=np.int32),np.ascontiguousarray(x))
        r=d.get_dispersion(p,grad=True);e=float(r['energy']);g=np.asarray(r['gradient'],float)
    if g.shape!=x.shape or not math.isfinite(e) or not np.isfinite(g).all():raise RuntimeError('Invalid dispersion E/g')
    return float(e),g


def corrected(out,spec,e):
    if spec['dispersion']=='none':return out
    old=out['energy_ledger'];terms=dict(old['terms'])
    if set(terms)!=set(TERMS) or terms['dispersion']!=0:raise RuntimeError('Dispersion duplicate or invalid energy ledger')
    terms['dispersion']=float(e);total=float(out['E'])+e;recomp=math.fsum(terms.values());res=recomp-total
    if not math.isfinite(total) or abs(res)>old['closure_tolerance']:raise RuntimeError('Corrected ledger fails closure')
    new=dict(out,E=total,energy_without_dispersion=out['E'])
    new['energy_ledger']=dict(old,model=spec,terms=terms,total=total,recomposed=recomp,closure_error=res,scope='SCF energy plus geometry-only dispersion; SCF_E excludes dispersion')
    return new
