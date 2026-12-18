"""SC02-G explicit override. No SC01 frame, no reuse of a different PES."""
import numpy as np
from oracle_r312 import Oracle
from solv_sc02 import plan
from basis_r7 import basis
from run_sc01 import check_profile

class Cold:
    @staticmethod
    def nearest(x):return None
    @staticmethod
    def remember(*args):pass

class AtlasOracle(Oracle):
    def __init__(self,els,settings,root,budget,report):
        cfg=dict(settings)
        cfg.pop('initial_geometry')
        if cfg['surface_scheme']!='sc02':raise ValueError('Missing SC02 surface policy')
        super().__init__(els,cfg,root,budget,report)
        self.orbitals=Cold()

def profile(d,options,driver):
    if d['dielectric'] is None:raise ValueError('--sc02 requires ADTS-SOLV(Water-GC2)')
    check_profile(d)
    if (driver!='evd' or d['method']!='hf' or d['basis']!='sto-3g' or
        d['solver'] not in ('dense','auto') or d['dispersion']!='none' or
        d['scf_mode']!='adaptive' or d['chol_tol']>1.e-10 or
        options.get('scf_residual_tol')!=1.e-11):
        raise ValueError('SC02-G requires HF STO-3G TightSCF AdaptiveSCF EVD, chol_tol <=1e-10, dense, no dispersion')
    d['standard_profile']='SC02-G-experimental'
    d['solvation']=dict(d['solvation'],model='ADTS-SOLV-Water-SC02-G',surface_scheme='sc02',
        profile='SC02-G-v1-'+str(d['surface_n']),diagonal_normalization='born-penalty',
        residual_check='original and scaled, absolute <= 1e-10',
        solver='dense',frame='local-bisectors-v1',electrostatic_only=True,
        qualification='experimental, uncalibrated, restricted domain',orbital_start='cold',
        exposure_floor=1e-10,gaussian_width_scale=.075)
    d['solvation'].pop('solver_relative_tolerance',None)
    options['solvent']='SC02-G'
    # Preserve the GC2 input data through the native resource estimator.
    # The independent multi-chart bound below is mandatory before entry.
def estimate(d,res,seeds):
    b=basis(tuple(d['elements']),d['basis'])
    rows=[]
    for x in seeds:
        charts,_,size=plan(d['elements'],np.asarray(x),b,d['surface_n'],res)
        rows.append(dict(count=len(charts),estimated_bytes=size))
    return rows
