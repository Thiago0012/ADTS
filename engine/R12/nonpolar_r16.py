"""Experimental smooth element-resolved solvent-accessible area term.
Coefficients MUST be supplied explicitly; none are advertised as fitted to GC2.
"""
import numpy as np
from scipy.integrate import lebedev_rule
from solvent import BOHR
from surface_r11 import exposure_block
from surface_r16 import ORDERS
HARTREE_KCAL=627.509474

def validate_profile(p,els):
    if not isinstance(p,dict) or set(p)!={'schema','id','provenance','probe_angstrom','width_bohr','points','radii_angstrom','gamma_kcal_mol_A2'}:raise ValueError('Invalid nonpolar profile keys')
    if p['schema']!='ADTS-SOLV-SASA-1' or not isinstance(p['id'],str) or not p['id'].strip() or not isinstance(p['provenance'],str) or not p['provenance'].strip():raise ValueError('Missing nonpolar identity or provenance')
    if type(p['points']) is not int or p['points'] not in ORDERS:raise ValueError('Unsupported SASA grid')
    for key,lower in [('probe_angstrom',0),('width_bohr',0)]:
        v=float(p[key]);
        if not np.isfinite(v) or v<lower or (key=='width_bohr' and v==0):raise ValueError('Invalid SASA '+key)
    for key in ('radii_angstrom','gamma_kcal_mol_A2'):
        if not isinstance(p[key],dict) or set(els)-set(p[key]):raise ValueError('Missing SASA element parameter in '+key)
        for v in p[key].values():
            if not np.isfinite(float(v)) or (key=='radii_angstrom' and float(v)<=0):raise ValueError('Invalid SASA '+key)
    return p

def area_features(els,x,p,block=128):
    """A_i in Angstrom^2, dA_i/dR in Angstrom^2/bohr. Smooth separate SAS cavity."""
    validate_profile(p,els);x=np.asarray(x,float);r=np.array([(float(p['radii_angstrom'][e])+float(p['probe_angstrom']))/BOHR for e in els]);n=p['points'];u,w=lebedev_rule(ORDERS[n]);u=u.T
    if np.any(w<=0):raise ValueError('Nonpositive quadrature weight')
    pos=(x[:,None,:]+r[:,None,None]*u).reshape(-1,3);own=np.repeat(np.arange(len(x)),n);weights=np.tile(w,len(x))*(r[own]*BOHR)**2
    areas=np.zeros(len(x));der=np.zeros((len(x),len(x),3))
    for k in range(0,len(pos),block):
        ix=slice(k,k+block);v,dv=exposure_block(x,r,pos[ix],own[ix],float(p['width_bohr']),floor=1e-10,derivative=True)
        np.add.at(areas,own[ix],weights[ix]*v);np.add.at(der,own[ix],weights[ix,None,None]*dv)
    return areas,der

def nonpolar_energy(els,x,p,block=128):
    a,d=area_features(els,x,p,block);gamma=np.array([float(p['gamma_kcal_mol_A2'][e]) for e in els])/HARTREE_KCAL
    return float(gamma@a),np.einsum('i,iaj->aj',gamma,d),a
