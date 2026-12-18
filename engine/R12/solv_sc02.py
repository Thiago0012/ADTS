"""Opt-in SC02-G: one density, independent regularized responses, moving AO basis."""
from time import perf_counter
import numpy as np
from scipy.special import erf
from atlas_sc02 import atlas,p_blocks,rotate
from surface_sc01 import geometry,gram,exposure,interaction
from solvent_r28 import radius_values,ao_potential
from solvent_r16 import electron_gradient,radial_derivative
from response_sc02 import Response

def plan(els,x,b,n,res):
    charts=atlas(els,x)
    blocks=tuple(p_blocks(b))
    L=len(b[0])
    m=n*len(x)
    pairs=L*(L+1)//2
    size=8*(len(charts)*(2*m*m+m*pairs+m*32+L*L*6)+m*m+
            12*n*n+res.block*(4*L*L+12*m+16*len(x)**2))
    limit=min(int(.8*res.limit),int(1.2*2**30))
    if size>limit:raise MemoryError(f'SC02 {len(charts)} charts need {size} bytes, cap {limit}')
    return charts,blocks,size

class Body:
    def __init__(self,x,els,b,z,r,n,B,width):
        self.x=x
        self.n=n
        self.r=r
        self.width=width
        self.p,self.owner,self.s,c=geometry(x,r,n)
        self.w=exposure(x,r,self.p,self.owner,width)
        self.response=Response(gram(self.p,self.s),np.sqrt(self.w),c/r[self.owner])
        self.i,self.j=np.tril_indices(len(b[0]))
        self.W=np.empty((len(self.p),len(self.i)))
        self.Vn=np.empty(len(self.p))
        for i in range(0,len(self.p),B):
            sl=slice(i,i+B)
            p,s=self.p[sl],self.s[sl,None]
            self.W[sl]=ao_potential(x,*b,p,self.s[sl])[:,self.i,self.j]
            a=np.linalg.norm(p[:,None]-x,axis=-1)
            self.Vn[sl]=np.divide(erf(a/(np.sqrt(2)*s)),a,
                  out=np.broadcast_to(np.sqrt(2/np.pi)/s,a.shape).copy(),where=a>1e-14)@z
    def evaluate(self,D,f):
        v=self.Vn+self.W@(D[self.i,self.j]*(1+(self.i!=self.j)))
        y,err=self.response.solve(v)
        q=-f*self.response.b*y
        V=np.empty_like(D)
        V[self.i,self.j]=V[self.j,self.i]=q@self.W
        return .5*(q@v),V,q,y,err
    def derivative(self,b,z,D,f,q,y,res):
        p,s,x=self.p,self.s,self.x
        ge=electron_gradient(x,*b,p,s,self.owner,q,D,block=res.block,res=res)
        gn=np.zeros_like(x)
        for a,c in enumerate(x):
            delta=p-c
            dist=np.linalg.norm(delta,axis=1)
            v=(q*z[a]*radial_derivative(dist,s)/np.maximum(dist,1e-100))[:,None]*delta
            np.add.at(gn,self.owner,v)
            gn[a]-=v.sum(0)
        gi=interaction(p,s,q,f,self.n)
        # dE/dF = -f*d*(y/b)^2/2. Historical exposure has F>=1e-10.
        # At zero b, dF=2 b db=0 for a smooth amplitude. No reciprocal of F.
        ratio=np.divide(y,self.response.b,out=np.zeros_like(y),where=self.response.b>0)
        _,dw=exposure(x,self.r,p,self.owner,self.width,derivative=True)
        gx=np.einsum('p,pak->ak',-.5*f*self.response.d*ratio**2,dw,optimize=True)
        return ge+gn+gi+gx

class Field:
    def __init__(self,els,x,b,z,eps,n,res,solver,radii,scheme,width,gamma,nonpolar):
        t=perf_counter()
        if (eps!=78.4 or solver not in ('dense','auto') or gamma or nonpolar is not None
                or width!=.25 or radii is not None or scheme!='sc02'):
            raise ValueError('SC02-G supports only the dense water electrostatic profile')
        self.f=1.-1./eps
        self.res=res
        charts,self.blocks,self.size=plan(els,x,b,n,res)
        self.center=x-x.mean(axis=0)
        self.jobs=[]
        self.state=None
        r=radius_values(els,radii)
        for a in charts:
            body=Body(self.center@a.Q,els,b,z,r,n,res.block,width)
            self.jobs.append((a,rotate(len(b[0]),self.blocks,a.Q),body))
        self.setup=perf_counter()-t
    def compute(self,D):
        if not np.isfinite(D).all() or np.max(abs(D-D.T))>1e-9:
            raise ValueError('Invalid density')
        E=0.
        V=np.zeros_like(D)
        meta=[]
        values=[]
        for a,T,body in self.jobs:
            Db=T.T@D@T
            e,v,q,y,err=body.evaluate(Db,self.f)
            V+=a.w*(T@v@T.T)
            E+=a.w*e
            values.append((Db,e,v,q,y))
            r=body.response
            meta.append(dict(triple=a.atoms,weight=a.w,energy=e,residual=err,charge=float(sum(q)),
                             factor_s=r.factor_s,assembly_s=r.assembly_s,solves=r.solves,solve_s=r.solve_s,
                             variational_error_bound=self.f*r.bound,lambda_lower=float(min(r.d))))
        self.state=(D.copy(),values)
        return E,V,dict(model='SC02-G-bisector-v1',scheme='sc02',solver='dense',setup_s=self.setup,
            nonpolar_area_energy=0.,electrostatic_energy=E,estimated_bytes=self.size,charts=meta,
            surface_residual=max(m['residual'] for m in meta),surface_points=len(body.p),
            induced_charge=sum(m['weight']*m['charge'] for m in meta))
    def close(self):
        self.state=None
        self.jobs.clear()

def explicit_gradient(els,x,b,z,field,D,n,return_components=False):
    if field.state is None or not np.array_equal(field.state[0],D):field.compute(D)
    parts={k:np.zeros_like(x) for k in ('centers','frame','AO','weights')}
    for (a,T,body),(Db,e,v,q,y) in zip(field.jobs,field.state[1],strict=True):
        g=body.derivative(b,z,Db,field.f,q,y,field.res)
        parts['centers']+=a.w*((g-g.mean(axis=0))@a.Q.T)
        def pull(L):return np.einsum('ijk,jk->i',a.dQ,L).reshape(x.shape)
        parts['frame']+=a.w*pull(field.center.T@g)
        J=2*D@T@v
        for s in field.blocks:parts['AO']+=a.w*pull(J[s,s])
        parts['weights']+=e*a.dw
    G=sum(parts.values())
    return (G,parts) if return_components else G
