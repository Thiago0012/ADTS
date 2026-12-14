"""Geometry-local SCF acceleration. No energy model or convergence tolerance changes."""
import numpy as np
from scipy.linalg import eigh, solve
from numba import njit
from gaussian import overlap

@njit(cache=False)
def cross_overlap(xnew,xold,A,L,ex,co,ns):
    """S(new,old) in the original, normalized contracted Cartesian AO basis."""
    n=len(A); T=np.zeros((n,n))
    for i in range(n):
        for j in range(n):
            for a in range(ns[i]):
                for b in range(ns[j]):
                    T[i,j]+=co[i,a]*co[j,b]*overlap(ex[i,a],ex[j,b],L[i],L[j],xnew[A[i]],xold[A[j]])
    return T

def project_guess(x,S,b,seed,occ):
    old,C=seed
    if old.shape!=x.shape or np.max(np.linalg.norm(old-x,axis=1))>.35:
        raise ValueError('Orbitals outside geometry trust radius (0.35 bohr)')
    T=S if np.array_equal(old,x) else cross_overlap(x,old,*b)
    P=[]; quality=[]
    for c,n in zip(C,occ):
        if c.shape!=(len(S),n) or not np.isfinite(c).all():raise ValueError('Invalid occupied orbital seed')
        if n==0:P.append(np.zeros_like(S));quality.append(1.);continue
        Y=solve(S,T@c,assume_a='pos');s,U=eigh(Y.T@S@Y)
        if s[0]<.7 or s[-1]>1.01:raise ValueError('Poor occupied-space projection')
        Y=Y@(U/np.sqrt(s))@U.T
        p=Y@Y.T
        if abs(np.sum(S*p)-n)>1e-8 or np.linalg.norm(p@S@p-p)>1e-7:raise ValueError('Projected density failed metric checks')
        P.append(p);quality.append(float(s[0]))
    return np.array(P),min(quality)

class OrbitalMemory:
    """Bounded, in-process, same-protocol only. Never treats a guess as a result."""
    def __init__(self,capacity=8):self.capacity=capacity;self.items=[]
    def remember(self,x,C,occ):
        x=np.array(x,copy=True);C=tuple(np.array(c[:,:n],copy=True) for c,n in zip(C,occ))
        self.items=[p for p in self.items if not np.array_equal(p[0],x)]
        self.items.append((x,C));self.items=self.items[-self.capacity:]
    def nearest(self,x):
        if not self.items:return None
        dist=[float(np.max(np.linalg.norm(x-q,axis=1))) for q,_ in self.items]
        i=int(np.argmin(dist));return self.items[i] if dist[i]<=.35 else None
