"""Local Wilson coordinates with exact chain rule for a fixed mass frame.
No change to the electronic surface or the final Cartesian classifier.
"""
import numpy as np
from numpy.linalg import norm
from optts_metric_r314 import Wilson,sym

def lift(J,weights,labels):
    # First solve bond/bend deformations. Only unresolved tangent components
    # are determined by periodic dihedrals and weak contacts.
    n=J.shape[1]
    stiff=np.array([r[0] in ('bond','angle','bend') for r in labels])
    D=np.diag(np.sqrt(weights));R=D[stiff]
    U,s,Vt=np.linalg.svd(R@J,full_matrices=True)
    rank=sum(s>1.e-8)
    if np.any((s>1.e-10)&(s<=1.e-8)):raise ValueError('ambiguous primitive rank')
    L=(Vt[:rank].T/s[:rank])@U[:,:rank].T@R
    if rank<n:
        N=Vt[rank:].T
        A=D[~stiff]@J@N
        u,a,v=np.linalg.svd(A,full_matrices=False)
        if len(a)<n-rank or a[-1]<1.e-6:raise ValueError('unresolved internal tangent')
        L+=N@(v.T/a)@u.T@D[~stiff]@(np.eye(len(J))-J@L)
    if norm(L@J-np.eye(n))>1.e-10:raise ValueError('inconsistent tangent')
    return L,rank

class Internal:
    def __init__(self,x,Q,elements):
        self.x=x.copy();self.Q=Q.copy()
        self.graph=Wilson(x,elements)
        self.rows=self.graph.rows(x,Q)
        self.z,self.J,self.k,self.labels=self.rows
        if self.graph.linear:raise ValueError('linear bend frame not qualified for nonlinear chart')
        self.L,self.rank=lift(self.J,self.k,self.labels)

    def cart(self,q):
        return self.x+(self.Q@q).reshape(self.x.shape)

    def evaluate(self,q):
        z,J,_,labels=self.graph.rows(self.cart(q),self.Q)
        if labels!=self.labels:raise ValueError('primitive change')
        A=self.L@J;sv=np.linalg.svd(A,compute_uv=False)
        if sv[-1]<.50 or sv[0]>2:raise ValueError('chart distortion')
        return self.L@(z-self.z),A,z-self.z

    def connection(self,q,g_eta,h=2.e-5):
        # Sum g_eta_i d^2 eta_i / dq dq. Only analytic primitive Jacobians
        # are differenced. No E/g calls.
        def grad(a):return self.evaluate(a)[1].T@g_eta
        K=np.column_stack([(grad(q+d)-grad(q-d))/(2*h) for d in h*np.eye(len(q))])
        if norm(K-K.T)>1.e-8*max(1.,norm(g_eta)):raise ValueError('inconsistent chart curvature')
        return sym(K)

    def invert(self,target,cap=.20):
        q=target.copy()
        for i in range(10):
            if norm(q)>.60 or norm(self.cart(q)-self.x,axis=1).max()>cap:
                raise ValueError('step domain')
            eta,A,dz=self.evaluate(q);r=eta-target
            if norm(r)<1.e-12:
                return q,A,dict(iterations=i,residual=norm(r),realized=eta,
                    normal=norm(np.sqrt(self.k)*(dz-self.J@eta)),
                    atom=norm(self.cart(q)-self.x,axis=1).max(),sv=np.linalg.svd(A,compute_uv=False))
            U,s,V=np.linalg.svd(A,full_matrices=False)
            step=V.T@((U.T@r)*s/(s*s+1.e-12))
            for k in range(6):
                t=q-step*(.5**k)
                if norm(self.evaluate(t)[0]-target)<norm(r):break
            else:raise ValueError('failed chart descent')
            q=t
        raise ValueError('no inverse')
