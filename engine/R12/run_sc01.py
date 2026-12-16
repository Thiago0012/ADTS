"""Explicit experimental Water launcher. Leaves legacy launcher defaults intact."""
import signal
import sys
import numpy as np
import run_r30 as base
from run_r312 import Report as PreviousReport
from oracle_r313 import Oracle as Parent
from frame_sc01 import CubicFrame
from surface_sc01 import SIGMA, FLOOR

VERSION = '0.27-rc1-r313-sc01'


def check_profile(d):
    if d['surface_scheme'] != 'lebedev-gc2' or d['surface_n'] not in (350,590,974):
        raise ValueError('SC01 requires Water-GC2 with 350, 590 or 974 points')
    if d['dielectric'] != 78.4 or d['surface_width'] != .25:
        raise ValueError('SC01 requires water epsilon 78.4, width 0.25 bohr')
    if d['nonpolar'] is not None or d['surface_gamma'] or d['radii']:
        raise ValueError('SC01 uses fixed pilot radii and electrostatics only')
    if d['method'] not in ('hf','pbe','pbe0') or (d['method'] != 'hf' and d['grid'][2] != 1):
        raise ValueError('SC01 requires HF or PBE/PBE0 with GridLebedev')
    if d['fixed_pivots'] is not None or d['derivative_budget'] or d['unrestricted'] or d['mult'] != 1:
        raise ValueError('SC01 requires adaptive pivots, unscreened gradients, restricted singlet')


class Oracle(Parent):
    @staticmethod
    def resolve_profile(d):
        if d['dielectric'] is None:
            return
        check_profile(d)
        chart = CubicFrame.choose(d['elements'], np.asarray(d['geometry']))
        d['standard_profile'] = 'SC01-experimental'
        d['solvation'] = dict(d['solvation'], model='ADTS-SOLV-Water-SC01',
            profile='SC01-experimental', surface_scheme='sc01', exposure_floor=FLOOR,
            exposure='normal-cdf-planar-convolution', gaussian_width_scale=SIGMA,
            gaussian_width_units='fraction of radius', diagonal_normalization='born-penalty',
            frame=chart.metadata(), qualification='experimental electrostatics, uncalibrated')

    def __init__(self, els, settings, root, budget, report):
        cfg = dict(settings)
        if cfg['dielectric'] is not None:
            check_profile(cfg)
            cfg['surface_scheme'] = 'sc01'
        super().__init__(els, cfg, root, budget, report)

    def choose_frame(self, els, initial):
        return CubicFrame.choose(els, initial)


class Report(PreviousReport):
    def line(self, s):
        return base.Report.line(self, s.replace('Version 0.39 | R27-CANDIDATE | Development build',
                                                'Version '+VERSION+' | Experimental Water'))
    def event(self, stage, **kw):
        if stage in ('ADTS_VERSION','RESUMED_SESSION'):
            kw['version'] = VERSION
        return base.CandidateReport.event(self,stage,**kw)


if __name__ == '__main__':
    def stop(sig, frame):
        raise KeyboardInterrupt(f'signal {sig}')
    signal.signal(signal.SIGTERM,stop)
    try:
        sys.exit(base.main(Oracle,Report,VERSION,'SC01 experimental aqueous electrostatics'))
    except (ValueError,OSError,KeyError,RuntimeError,MemoryError,IndexError,TypeError) as e:
        print('ADTS INPUT/EXECUTION ERROR ['+base.diagnostic(str(e))[0]+']: '+str(e),file=sys.stderr)
        sys.exit(2)
