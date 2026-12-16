"""R28 exact dense residual reuse. Same cavity, kernel, factorization and tolerance.
Retain original dense matrix only within explicit memory guard. CG unchanged.
"""
import numpy as np
from scipy.special import erf
from scipy.linalg import cho_factor,cho_solve
from scipy.sparse.linalg import LinearOperator,cg
from solvent import RAD,BOHR,ao_potential
from surface_r11 import exposure_block,radius_values,area_energy
from surface_r16 import geometry
from nonpolar_r16 import nonpolar_energy
import tempfile, pathlib, time
from adjoint_r12 import emit

def kernel(p,s,q,t):
    r=np.linalg.norm(p[:,None]-q[None,:],axis=-1);w=np.sqrt(s[:,None]**2+t[None,:]**2);return np.divide(erf(r/(np.sqrt(2)*w)),r,out=np.sqrt(2/np.pi)/w,where=r>1e-14)
class Cavity:
    def __init__(self,x,r,n,res,solver='auto',tol=1e-10,scheme='fibonacci',width=.25):
        if n<24 or np.any(r<=0) or not 0<tol<1:raise ValueError('Invalid cavity parameters')
        self.res=res;self.tol=tol;self.r=np.asarray(r);self.n=n;M=len(x)*n;B=min(res.block,M)
        res.check(8*(12*n*n+B*M*12+M*len(x)*6+M*20),'Cavity work blocks and sphere normalization')
        self.scheme=scheme;self.width=width
        if scheme == 'sc01':
            from surface_sc01 import geometry as nodes, exposure
            self.p,self.owner,self.s,self.shift = nodes(x,r,n)
        else:
            exposure = exposure_block
            self.p,self.owner,self.s,self.shift=geometry(x,r,n,scheme,width)
        self.w=np.concatenate([exposure(x,r,self.p[k:k+B],self.owner[k:k+B],width) for k in range(0,M,B)])
        self.diag0 = 1/(np.sqrt(np.pi)*self.s)
        self.scale = None
        if scheme == 'sc01':
            self.penalty = self.shift/r[self.owner]
            self.correction = self.penalty/self.w
            self.diag = self.diag0+self.correction
        else:
            self.diag = (self.diag0+self.shift/r[self.owner])/self.w
            self.correction = self.diag-self.diag0
        if np.any(self.diag<=0):raise RuntimeError('Nonpositive cavity diagonal')
        if solver=='auto':solver='dense' if 8*M*M*3<res.limit*.40 else 'cg'
        self.solver=solver;self.cf=None;self.matrix=None
        if solver=='dense':
            res.check(8*(3*M*M+12*B*M),'Dense cavity factorization')
            if scheme == 'sc01':
                from surface_sc01 import gram
                A = gram(self.p,self.s).T
            else:
                A=np.empty((M,M),order='F')
                for k in range(0,M,B):A[k:k+B]=kernel(self.p[k:k+B],self.s[k:k+B],self.p,self.s)
            A[np.diag_indices(M)]+=self.correction
            # The original array is kept solely for independent residual evaluation.
            # Factor and matrix fit within the existing conservative 3M^2 estimate.
            if 8*(3*M*M+12*B*M)<=.4*res.limit:
                self.matrix = A
                A = A.copy(order='F')
            if scheme == 'sc01':
                # Congruence preconditioning only. Residual is always unscaled.
                self.scale = 1/np.sqrt(self.diag)
                A *= self.scale[:,None]
                A *= self.scale[None,:]
            self.cf = cho_factor(A,lower=True,overwrite_a=True,check_finite=False)
        elif solver!='cg':raise ValueError('Unknown cavity solver')
        emit(res,'CAVITY_RESIDUAL_OPERATOR',solver=solver,operator='dense_cached_exact_matrix' if self.matrix is not None else 'direct_kernel',retained_bytes=0 if self.matrix is None else self.matrix.nbytes)
    def matvec(self,v):
        if self.matrix is not None:return self.matrix@v
        out=self.correction*v
        for k in range(0,len(v),self.res.block):out[k:k+self.res.block]+=kernel(self.p[k:k+self.res.block],self.s[k:k+self.res.block],self.p,self.s)@v
        return out
    def solve(self,rhs):
        if self.scale is not None:
            q = self.scale*cho_solve(self.cf,self.scale*rhs,check_finite=False)
            info = 0
        elif self.cf is not None:q=cho_solve(self.cf,rhs,check_finite=False);info=0
        else:
            n=len(rhs);op=LinearOperator((n,n),matvec=self.matvec,dtype=float);pre=LinearOperator((n,n),matvec=lambda x:x/self.diag,dtype=float);q,info=cg(op,rhs,M=pre,rtol=self.tol*.1,atol=1e-13,maxiter=4*n)
        residual=float(np.linalg.norm(self.matvec(q)-rhs));bound=max(1e-10,self.tol*np.linalg.norm(rhs));
        if info or not np.isfinite(residual) or residual>bound:raise RuntimeError(f'Cavity solution residual {residual:.3e}, target {bound:.3e}, info={info}')
        return q,residual
class BlockField:
    def __init__(self,els,x,b,z,eps,n,res,solver='auto',radii=None,scheme='fibonacci',width=.25,gamma=0.,nonpolar=None):
        if not np.isfinite(eps) or eps<1:raise ValueError('Invalid dielectric')
        self.f=1-1/eps;self.res=res;r=radius_values(els,radii);self.cav=Cavity(x,r,n,res,solver,scheme=scheme,width=width);self.area_E,self.area_G=area_energy(x,r,n,gamma,"lebedev" if scheme=="lebedev-gc2" else scheme,width,res.block) if gamma else (0.,np.zeros_like(x));self.nonpolar=nonpolar;self.sasa=None
        if nonpolar is not None:
            if gamma:raise ValueError("Choose legacy surface_gamma OR experimental nonpolar profile")
            res.check(8*(len(x)*nonpolar["points"]*12+len(x)**2*3+res.block*len(x)*24),"Experimental SASA work arrays")
            self.area_E,self.area_G,self.sasa=nonpolar_energy(els,x,nonpolar,res.block)
        self.p=self.cav.p;self.s=self.cav.s;self.w=self.cav.w
        N=len(b[0]);self.i,self.j=np.tril_indices(N);P=len(self.i);M=len(self.p);res.check(8*(res.block*N*N+res.block*P+M*len(x)*3+N*N*30),'AO potential blocks');res.disk(8*M*P);self.tmp=tempfile.TemporaryDirectory(dir=res.scratch,prefix='adts_W_');self.W=np.memmap(pathlib.Path(self.tmp.name)/'potential.bin',mode='w+',shape=(M,P),dtype='float64');self.Vn=np.empty(M)
        emit(res,"SOLVENT_POTENTIAL_BEGIN",points=M,pairs=P,bytes=8*M*P);last=time.monotonic()
        for k in range(0,M,res.block):
            p=self.p[k:k+res.block];s=self.s[k:k+len(p)];self.W[k:k+len(p)]=ao_potential(x,*b,p,s)[:,self.i,self.j];r=np.linalg.norm(p[:,None]-x[None,:],axis=-1);self.Vn[k:k+len(p)]=np.divide(erf(r/(np.sqrt(2)*s[:,None])),r,out=np.sqrt(2/np.pi)/s[:,None]*np.ones_like(r),where=r>1e-14)@z
            if k==0 or time.monotonic()-last>=15:emit(res,"SOLVENT_POTENTIAL_PROGRESS",done=min(k+res.block,M),total=M);last=time.monotonic()
        self.W.flush()
        emit(res,"SOLVENT_POTENTIAL_COMPLETE",points=M)
    def compute(self,D):
        d=D[self.i,self.j]*(1+(self.i!=self.j));v=self.Vn.copy();B=self.res.block
        for k in range(0,len(v),B):v[k:k+B]+=self.W[k:k+B]@d
        q,err=self.cav.solve(-self.f*v);m=np.zeros(len(d))
        for k in range(0,len(v),B):m+=q[k:k+B]@self.W[k:k+B]
        V=np.empty_like(D);V[self.i,self.j]=V[self.j,self.i]=m
        return .5*float(v@q)+self.area_E,V,dict(nonpolar_area_energy=self.area_E, electrostatic_energy=.5*float(v@q),scheme=self.cav.scheme,width=self.cav.width,surface_points=len(q),induced_charge=float(q.sum()),surface_residual=err,solver=self.cav.solver,packed_potential_bytes=self.W.nbytes,exposure_sum=float(sum(self.w)))
    def close(self):
        self.W.flush();self.W._mmap.close();self.tmp.cleanup()

from solvent_r16 import SolvationField as PreviousField
class SolvationField(PreviousField):
    def __init__(self,*a,**kw):BlockField.__init__(self,*a,**kw)
    def compute(self,D):
        e,v,meta=super().compute(D)
        if self.cav.scheme == 'sc01':
            from surface_sc01 import SIGMA
            meta.update(model='ADTS-SOLV-Water-SC01', sigma_over_radius=SIGMA,
                        exposure='normal-cdf-planar-convolution', diagonal='born-penalty')
        meta['residual_operator']='dense_cached_exact_matrix' if self.cav.matrix is not None else 'direct_kernel';meta['retained_cavity_bytes']=0 if self.cav.matrix is None else self.cav.matrix.nbytes;return e,v,meta
    def close(self):
        super().close();self.cav.matrix=None;self.cav.cf=None
