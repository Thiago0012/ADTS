"""Experimental weighted Gaussian conductor discretization (GC2).
No orientation-dependent realignment, no abrupt point pruning; fixed grid per job.
"""
from functools import lru_cache
import numpy as np
from scipy.special import erf
from scipy.integrate import lebedev_rule
from solvent import matrix
from surface_r11 import geometry as gc1_geometry, unit_surface, exposure_block

ORDERS={50:11,110:17,194:23,350:31,590:41,974:53,1454:65,2030:77,2702:89,3470:101,4334:113,5810:131}
@lru_cache(maxsize=12)
def weighted_unit(n):
    if n not in ORDERS:raise ValueError('Unsupported GC2 Lebedev grid size')
    u,w=lebedev_rule(ORDERS[n]);u=u.T
    if np.any(w<=0) or not np.isclose(w.sum(),4*np.pi):raise ValueError('GC2 requires positive spherical weights summing to 4pi')
    s=.35*np.sqrt(w);a=w/(4*np.pi);K=matrix(u,s);v=erf(1/(np.sqrt(2)*s))
    correction=(v-K@a)/a
    # Positive diagonal correction ensures SPD for the Coulomb Gram matrix even with exposure.
    if not np.isfinite(correction).all() or min(correction)<=0:raise ValueError('GC2 quadrature has nonpositive self correction')
    for v in (u,s,correction):v.setflags(write=False)
    return u,s,correction

def geometry(x,r,n,scheme='fibonacci',width=.25):
    if scheme!='lebedev-gc2':return gc1_geometry(x,r,n,scheme,width)
    x=np.asarray(x,float);r=np.asarray(r,float)
    if x.shape!=(len(r),3) or not np.isfinite(x).all() or not np.isfinite(r).all() or np.any(r<=0) or not np.isfinite(width) or width<=0:raise ValueError('Invalid GC2 cavity')
    u,s,c=weighted_unit(n)
    return (x[:,None,:]+r[:,None,None]*u).reshape(-1,3),np.repeat(np.arange(len(r)),n),(r[:,None]*s).ravel(),np.tile(c,len(r))
