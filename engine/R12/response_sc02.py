"""Regularized congruence for the SC01 full Gaussian Gram kernel."""
from time import perf_counter
import numpy as np
from scipy.linalg import cho_factor,cho_solve

class Response:
    """Geometry-local factor. K includes its Gaussian self term. b=sqrt(exposure)."""
    def __init__(self,K,b,penalty):
        t=perf_counter()
        self.b=np.array(b,float)
        self.d=np.array(penalty,float)
        if (self.b.ndim!=1 or self.d.shape!=self.b.shape or not len(b) or
                not np.isfinite(self.b).all() or not np.isfinite(self.d).all()
                or min(self.b)<0 or max(self.b)>1 or min(self.d)<=0):
            raise ValueError('Invalid exposure or self correction')
        if K.shape!=(len(b),len(b)) or not np.isfinite(K).all():
            raise ValueError('Invalid Gram matrix')
        for i in range(0,len(b),128):
            if np.max(abs(K[i:i+128]-K.T[i:i+128]))>1e-12:
                raise ValueError('Gaussian kernel not symmetric')
        B=self.B=np.array(K,float,order='C')
        B*=self.b[:,None]
        B*=self.b[None,:]
        B.flat[::len(b)+1]+=self.d
        self.assembly_s=perf_counter()-t
        t=perf_counter()
        self.cf=cho_factor(B,lower=True,check_finite=False)
        self.factor_s=perf_counter()-t
        self.solves=0
        self.solve_s=0.
        self.bound=0.
    def solve(self,v):
        t=perf_counter()
        u=self.b*v
        y=cho_solve(self.cf,u,check_finite=False)
        r=self.B@y-u
        # Check in original units on visible sites as well as in transformed units.
        a=np.linalg.norm(r)
        c=np.linalg.norm(np.divide(r,self.b,out=np.zeros_like(r),where=self.b>0))
        if not np.isfinite(a+c) or max(a,c)>1.e-10:
            raise ArithmeticError('SC02 inaccurate response')
        self.bound=max(self.bound,a*a/(2*min(self.d)))
        self.solves+=1
        self.solve_s+=perf_counter()-t
        return y,float(c)
