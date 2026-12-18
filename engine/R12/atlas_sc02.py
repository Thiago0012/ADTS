"""SC02-G v1. Permutation-closed local bisectors in bohr, with analytic Jacobians."""
from dataclasses import dataclass
from itertools import combinations
import numpy as np

@dataclass(frozen=True)
class Chart:
    atoms: tuple
    Q: np.ndarray
    dQ: np.ndarray   # (3N,3,3)
    w: float
    dw: np.ndarray   # (N,3)

def ramp(x,lo,hi):
    if x<=lo:return 0.,0.
    if x>=hi:return 1.,0.
    u=(x-lo)/(hi-lo)
    return u**3*(10+u*(-15+6*u)),30*u*u*(1-u)**2/(hi-lo)

def unit(v,dv):
    r=np.linalg.norm(v)
    if r<1e-12:raise ValueError('SC02 degenerate chart')
    a=v/r
    dr=dv@a
    return a,(dv-dr[:,None]*a)/r,r,dr

def triples(els):
    metals=[i for i,a in enumerate(els) if a in ('Si','Al')]
    oxygen=[i for i,a in enumerate(els) if a=='O']
    if len(metals)>=2 and oxygen:
        for i in oxygen:
            for j,k in combinations(metals,2):yield i,j,k
    elif metals and len(oxygen)>=2:
        for j,k in combinations(oxygen,2):yield metals[0],j,k
    else:
        for i,a in enumerate(els):
            if a=='H':continue
            for j,k in combinations([j for j in range(len(els)) if j!=i],2):
                if len(oxygen)==2 and sorted(els)==['H','H','O','O'] and els[j]==els[k]:continue
                yield i,j,k

def atlas(els,x):
    x=np.asarray(x,float)
    if x.shape!=(len(els),3) or not np.isfinite(x).all():raise ValueError('SC02 geometry')
    if not 3<=len(els)<=32:raise ValueError('SC02 nonlinear domain 3..32 atoms')
    dx=np.eye(x.size).reshape(x.size,*x.shape)
    raw=[]
    for i,j,k in triples(els):
        a,da,r,dr=unit(x[j]-x[i],dx[:,j]-dx[:,i])
        b,db,s,ds=unit(x[k]-x[i],dx[:,k]-dx[:,i])
        ab=a@b
        t=1.-ab**2
        p,dpdt=ramp(t,.005,.18)
        if not p:continue
        dp=-2*dpdt*ab*(da@b+db@a)
        for m,d,dd in ((j,r,dr),(k,s,ds)):
            cut=(2.3,3.1) if els[m]=='H' and sorted(els)==['H','H','O','O'] else (3.7,4.9)
            off,doff=ramp(d,*cut)
            u=np.exp(-.06*d*d)
            fac=(1-off)*u
            dp=dp*fac-p*(doff*u+.12*d*fac)*dd
            p*=fac
        if p<=0:continue
        # Swapping the two neighbors flips columns 2 and 3, a Lebedev symmetry.
        u,du,*_=unit(a+b,da+db)
        v,dv,*_=unit(a-b,da-db)
        Q=np.column_stack((u,v,np.cross(u,v)))
        J=np.stack((du,dv,np.cross(du,v)+np.cross(u,dv)),axis=2)
        raw.append(((i,j,k),Q,J,p,dp))
    total=sum(z[3] for z in raw)
    if not np.isfinite(total) or total<=1e-6:
        raise ValueError('SC02 no regular local chart (linear, near-linear or outside support)')
    dtotal=sum(z[4] for z in raw)
    return [Chart(key,Q,J,p/total,((dp-(p/total)*dtotal)/total).reshape(x.shape))
            for key,Q,J,p,dp in raw]

def p_blocks(b):
    atoms,L,ex,co,ns=b
    i=0
    while i<len(L):
        if not L[i].any():i+=1;continue
        s=slice(i,i+3)
        if not np.array_equal(L[s],np.eye(3)) or not all(np.all(v[s]==v[i]) for v in (atoms,ex,co,ns)):
            raise ValueError('SC02 requires complete ordered Cartesian p shells')
        yield s
        i+=3

def rotate(n,blocks,Q):
    T=np.eye(n)
    for s in blocks:T[s,s]=Q
    return T
