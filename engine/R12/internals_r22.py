"""Redundant smooth internal-coordinate metric and invariant local descriptor.
All coordinates in bohr; metric only, not an added molecular potential.
Fixed atom labels; no discontinuous bond-list changes. O(N^3) angles and local torsions; dense metric intended for small/medium molecules.
"""
import numpy as np
from itertools import combinations
from scipy.special import expit
from scipy.spatial.distance import cdist
from scipy.sparse.csgraph import minimum_spanning_tree

# Approximate covalent radii in bohr, used solely to scale a positive metric.
RADII={'H':.31/.529177210903,'C':.76/.529177210903,'N':.71/.529177210903,'O':.66/.529177210903,'Si':1.11/.529177210903,'Al':1.21/.529177210903,'Na':1.66/.529177210903,'F':.57/.529177210903,'Cl':1.02/.529177210903}

def _unit(v,J,eps=0.):
    l=np.sqrt(v@v+eps*eps);u=v/l
    return u,(J-u[:,None]*(u@J)[None,:])/l

def _cross(a,A,b,B):
    return np.cross(a,b),np.cross(A.T,b).T+np.cross(a,B.T).T

def _dot(a,A,b,B):return float(a@b),a@B+b@A

def internal_rows(x,Q,elements=None,return_values=False):
    x=np.asarray(x,float);Q=np.asarray(Q,float);n=len(x);d=Q.shape[1];D=Q.reshape(n,3,d)
    radii=np.array([RADII.get(e,1.6) for e in elements]) if elements is not None else np.full(n,1.5)
    if len(radii)!=n:raise ValueError('Element/geometry size mismatch')
    rows=[];weights=[];kinds=[];values=[];units={};contact={}
    # Bounded local metric for larger molecules: local neighbor union plus MST
    # maintains fragment coupling without O(N^3) rows. The energy is untouched.
    if n>32:
        dist=cdist(x,x);np.fill_diagonal(dist,np.inf)
        edges={tuple(sorted((i,int(j)))) for i in range(n) for j in np.argsort(dist[i])[:8]}
        mt=minimum_spanning_tree(np.where(np.isfinite(dist),dist,0.)).tocoo();edges.update(tuple(sorted((int(i),int(j)))) for i,j in zip(mt.row,mt.col));pairs=sorted(edges)
    else:pairs=list(combinations(range(n),2))
    neighbors=[[] for _ in range(n)]
    for i,j in pairs:
        neighbors[i].append(j);neighbors[j].append(i)
        v=x[j]-x[i];J=D[j]-D[i];r=np.linalg.norm(v)
        if r<.15:raise ValueError('Overlapping nuclei')
        u,U=_unit(v,J);units[i,j]=(u,U);units[j,i]=(-u,-U)
        w=float(expit((1.30*(radii[i]+radii[j])-r)/.45));contact[i,j]=contact[j,i]=w
        rows.append(u@J);weights.append(.06*np.exp(-.18*r)+.65*w);kinds.append('distance');values.append(float(r))
    # Smooth cos(angle); no arccos singularity. Pair stretch + positive floor
    # retains rank at linear geometries where cos derivative vanishes.
    for j in range(n):
        for i,k in combinations(neighbors[j],2):
            w=contact[j,i]*contact[j,k];a,A=units[j,i];b,B=units[j,k];val,J=_dot(a,A,b,B)
            rows.append(J);weights.append(.18*w);kinds.append('angle_cos');values.append(val)
    # For the metric only, select torsion central bonds from reference geometry.
    # Rebuild at recartography; no energy, gradient or descriptor discontinuity.
    for j,k in pairs:
        if contact[j,k]<.08:continue
        b,B=units[j,k]
        for i in neighbors[j]:
            if i in (j,k) or contact[i,j]<.08:continue
            for l in neighbors[k]:
                if l in (i,j,k) or contact[k,l]<.08:continue
                a,A=units[j,i];c,C=units[k,l];p,P=_cross(a,A,b,B);q,Qq=_cross(b,B,c,C)
                p,P=_unit(p,P,.10);q,Qq=_unit(q,Qq,.10);z,Z=_cross(p,P,q,Qq)
                vc,jc=_dot(p,P,q,Qq);vs,js=_dot(b,B,z,Z);w=.04*contact[i,j]*contact[j,k]*contact[k,l]
                rows.extend([jc,js]);weights.extend([w,w]);kinds.extend(['torsion_cos','torsion_sin']);values.extend([vc,vs])
    result=(np.asarray(rows).reshape(-1,d),np.asarray(weights),kinds)
    return (*result,np.asarray(values)) if return_values else result

def metric(x,Q,elements=None):
    B,w,kinds=internal_rows(x,Q,elements);H=.06*np.eye(Q.shape[1])+B.T@(w[:,None]*B)
    return H,dict(rows=len(B),rank=int(np.linalg.matrix_rank(B,tol=1e-9)),counts={k:kinds.count(k) for k in sorted(set(kinds))},minimum_eigenvalue=float(np.min(np.linalg.eigvalsh(H))))

class PairDescriptor:
    """Smooth fixed-label all-pair inverse distances. Invariant to rigid motion
    and reflection; not injective across unlabeled/permuted atoms. Prior handles
    missing first-order bending information near linear/planar geometries."""
    def __init__(self,origin,Q):
        self.origin=np.asarray(origin,float);self.Q=np.asarray(Q,float);self.i,self.j=np.triu_indices(len(origin),1)
        self.D=self.Q.reshape(len(origin),3,-1);self.D=self.D[self.i]-self.D[self.j];self.scale=np.linalg.norm(self.origin[self.i]-self.origin[self.j],axis=1)
        self.scale=np.maximum(self.scale,.5)
    def __call__(self,q):
        x=self.origin+(self.Q@q).reshape(self.origin.shape);v=x[self.i]-x[self.j];r=np.sqrt(np.sum(v*v,axis=1)+.05**2)
        return self.scale/r, -self.scale[:,None]*np.einsum('ij,ijk->ik',v,self.D)/r[:,None]**3
