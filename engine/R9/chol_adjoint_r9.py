"""Reverse derivative of a fixed-pivot, fixed-rank Cholesky approximation.
Rows and their adjoints are packed symmetric AO pairs. No derivative of a discrete
pivot choice is asserted; smoothness must be tested when the choice changes.
"""
import numpy as np

def reverse(L,pivots,G):
    L=np.asarray(L); G=np.array(G,copy=True); pivots=np.asarray(pivots,int)
    if L.shape!=G.shape or len(pivots)!=len(L): raise ValueError('shape')
    for k in range(len(L)-1,-1,-1):
        p=pivots[k]; s=L[k,p]; g=G[k].copy()
        if not np.isfinite(s) or s<=0: raise ValueError('nonpositive pivot')
        u=g/s;u[p]-=np.dot(g,L[k])/(2*s*s)
        if k:
            G[:k]-=L[:k,p,None]*u[None,:]
            G[:k,p]-=L[:k]@u
        G[k]=u
    return G

def energy_adjoint(factors,P,ax):
    i,j=factors.ij.T;D=P.sum(0);w=1+(i!=j);rows=np.concatenate(factors.blocks,axis=0);G=np.empty_like(rows)
    for k,l in enumerate(rows):
        B=np.empty_like(D);B[i,j]=B[j,i]=l
        W=np.sum(D*B)*D-ax*sum(p@B@p for p in P)
        G[k]=w*W[i,j]
    return reverse(rows,factors.pivots,G)

def fixed(A,pivots):
    L=[]
    for p in pivots:
        L0=np.asarray(L).reshape(-1,len(A));v=A[:,p]-L0.T@L0[:,p];L.append(v/np.sqrt(v[p]))
    return np.array(L)
