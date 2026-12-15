"""Use the same fixed-protocol parser for the existing R27 sampled grid audit."""
import bootstrap_r12
import numpy as np
import qualify_r27 as q
from standard_r27 import parse
from energy_r27 import gradient as native_gradient

def checked_gradient(*args,**kwargs):
    r,g=native_gradient(*args,**kwargs)
    if not np.isfinite(r['E']) or not np.isfinite(g).all():
        raise RuntimeError('Nonfinite electronic result in sampled qualification')
    return r,g

if __name__=='__main__':
    q.parse=parse;q.gradient=checked_gradient
    try:raise SystemExit(q.main())
    except (ValueError,RuntimeError,OSError) as e:
        print('ADTS QUALIFICATION NOT COMPLETED: '+str(e));raise SystemExit(2)
