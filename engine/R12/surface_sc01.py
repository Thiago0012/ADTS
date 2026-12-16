"""Water SC01: fixed relative Gaussian width and continuum exposure penalty."""
from functools import lru_cache
from math import sqrt, erf, exp, pi
import numpy as np
from numba import njit, prange
from scipy.integrate import lebedev_rule
from scipy.special import ndtr
from surface_r16 import ORDERS

SIGMA = 0.075
FLOOR = 1.e-10


@njit(parallel=True, cache=True)
def gram(p, s):
    m = len(s)
    a = np.empty((m, m))
    for i in prange(m):
        for j in range(i+1):
            d2 = sum3(p, i, j)
            v = sqrt(2*(s[i]**2+s[j]**2))
            if d2 < 1.e-12*v*v:
                k = (2/sqrt(pi))/v*(1-d2/(3*v*v))
            else:
                d = sqrt(d2)
                k = erf(d/v)/d
            a[i, j] = k
            a[j, i] = k
    return a


@njit(inline='always')
def sum3(p, i, j):
    return (p[i,0]-p[j,0])**2+(p[i,1]-p[j,1])**2+(p[i,2]-p[j,2])**2


@njit(parallel=True, cache=True)
def interaction(p, s, q, f, n):
    """Ordered row contractions of q^T dK q/(2f). Own-sphere dK is zero."""
    out = np.zeros_like(p)
    for i in prange(len(p)):
        u = v = w = 0.
        for j in range(len(p)):
            if i//n == j//n:
                continue
            r2 = sum3(p, i, j)
            a = sqrt(2*(s[i]**2+s[j]**2))
            t = r2/(a*a)
            if t < 1.e-5:
                k = 4/sqrt(pi)/a**3*(-1/3 + t/5 - t*t/14)
            else:
                d = sqrt(r2)
                k = (2/sqrt(pi)*exp(-t)/a-erf(d/a)/d)/r2
            u += k*q[j]*(p[i,0]-p[j,0])
            v += k*q[j]*(p[i,1]-p[j,1])
            w += k*q[j]*(p[i,2]-p[j,2])
        out[i,0] = u*q[i]/f
        out[i,1] = v*q[i]/f
        out[i,2] = w*q[i]/f
    return out.reshape((-1,n,3)).sum(axis=1)


@lru_cache(maxsize=6)
def unit(n, sigma=SIGMA):
    u, w = lebedev_rule(ORDERS[n])
    u = np.ascontiguousarray(u.T)
    a = w/(4*pi)
    if min(a) <= 0 or abs(sum(a)-1) > 1.e-12:
        raise ValueError('SC01 requires positive normalized weights')
    s = np.full(n, sigma)
    c = (erf(1/(sqrt(2)*sigma))-gram(u, s)@a)/a
    if not np.isfinite(c).all() or min(c) <= 0:
        raise ValueError('SC01 nonpositive self correction')
    for arr in (u, a, c):
        arr.setflags(write=False)
    return u, a, c


def exposure(x, r, p, owner, width, derivative=False):
    dx = p[:,None]-x
    # Gaussian average of a locally planar diffuse interface. Both widths are in bohr.
    width = np.hypot(width, SIGMA*r[owner,None])
    d = np.sqrt((dx*dx).sum(axis=-1)+width**2)
    z = (d-np.sqrt(r*r+width**2))/width
    masks = ndtr(z)
    rows = np.arange(len(p))
    masks[rows,owner] = 1.
    a = masks.prod(axis=1)*(1-FLOOR)
    if not derivative:
        return a + FLOOR
    deriv = np.exp(-.5*z*z)/(sqrt(2*pi)*width)
    deriv[rows,owner] = 0.
    dw = -(a[:,None]*deriv/(masks*d))[:,:,None]*dx
    dw[rows,owner] = -dw.sum(axis=1)
    return a + FLOOR, dw


def geometry(x, r, n):
    u, _, c = unit(n)
    p = (x[:,None]+r[:,None,None]*u).reshape(-1,3)
    owner = np.repeat(np.arange(len(r)),n)
    return p, owner, SIGMA*r[owner], np.tile(c,len(r))
