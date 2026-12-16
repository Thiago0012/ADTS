"""ADTS-SOLV R16: GC1 compatibility and experimental GC2 weighted discretization.
No SMD equivalence or physical calibration is claimed.
"""
import numpy as np
from dataclasses import dataclass
from solvent import RAD
from cavity_r16 import BlockField
from solvent_gradient_r5 import radial_derivative
from surface_r11 import exposure_block
from solv_kernel_r15 import electron_gradient
from adjoint_r12 import emit

MODEL_ID='ADTS-SOLV-GC1'
WATER_PROFILE='water-gc1-2026.1'
WATER=dict(dielectric=78.4,surface_n=200,surface_scheme='fibonacci',surface_width=.25,surface_gamma=0.,solver='auto')

@dataclass(frozen=True)
class ReactionState:
    """Stationary surface charge solution for one density on a fixed cavity."""
    potential: np.ndarray
    charge: np.ndarray
    residual: float


def solve_state(field,D):
    D=np.asarray(D,float)
    n=int(field.i[-1])+1
    if D.shape!=(n,n) or not np.isfinite(D).all() or np.max(abs(D-D.T))>1e-9:
        raise ValueError('ADTS-SOLV requires a finite symmetric total AO density')
    packed=D[field.i,field.j]*(1+(field.i!=field.j));v=field.Vn.copy();B=field.res.block
    for k in range(0,len(v),B):v[k:k+B]+=field.W[k:k+B]@packed
    q,err=field.cav.solve(-field.f*v)
    v.setflags(write=False);q.setflags(write=False)
    return ReactionState(v,q,err)


class SolvationField(BlockField):
    """Fixed-geometry field. Legacy cavity and AO potential, one coherent state.

    compute(D) -> (energy in Eh, AO Fock contribution in Eh, metadata).
    reaction_state(D) -> immutable surface potential/charges for the same density.
    Cache belongs to this field instance only; never reused across geometries.
    """
    _density=None
    _state=None

    def reaction_state(self,D):
        if self._density is not None and np.array_equal(self._density,D):
            return self._state
        state=solve_state(self,D)
        self._density=np.array(D,dtype=float,copy=True);self._state=state
        return state

    def compute(self,D):
        state=self.reaction_state(D);v,q=state.potential,state.charge;B=self.res.block
        m=np.zeros(len(self.i))
        for k in range(0,len(v),B):m+=q[k:k+B]@self.W[k:k+B]
        V=np.empty_like(D,dtype=float);V[self.i,self.j]=V[self.j,self.i]=m
        elec=.5*float(v@q)
        return elec+self.area_E,V,dict(nonpolar_area_energy=self.area_E,electrostatic_energy=elec,scheme=self.cav.scheme,width=self.cav.width,surface_points=len(q),induced_charge=float(q.sum()),surface_residual=state.residual,solver=self.cav.solver,packed_potential_bytes=self.W.nbytes,exposure_sum=float(sum(self.w)),model="ADTS-SOLV-GC2" if self.cav.scheme=="lebedev-gc2" else MODEL_ID,nonpolar_profile=self.nonpolar["id"] if self.nonpolar else None,sasa_angstrom2=self.sasa.tolist() if self.sasa is not None else None)

    def close(self):
        self._density=None;self._state=None
        super().close()


def effective_profile(d):
    if d['dielectric'] is None: return None
    radii=d.get('radii') or RAD
    missing=set(d['elements'])-set(radii)
    if missing:raise ValueError('ADTS-SOLV: missing cavity radii for '+', '.join(sorted(missing)))
    return dict(model="ADTS-SOLV-GC2" if d["surface_scheme"]=="lebedev-gc2" else MODEL_ID,profile=d.get('solvent_profile','legacy-explicit'),
        dielectric=d['dielectric'],surface_n=d['surface_n'],surface_scheme=d['surface_scheme'],
        surface_width_bohr=d['surface_width'],surface_gamma_Eh_per_bohr2=d['surface_gamma'],
        exposure_floor=1e-10,solver=d['solver'],solver_relative_tolerance=1e-10,
        radii_angstrom={e:radii[e] for e in sorted(set(d['elements']))},
        kernel='r15-shared-hermite-parallel',nonpolar_calibrated=False,nonpolar_profile=d.get('nonpolar'),gaussian_width_scale=.35 if d['surface_scheme']=='lebedev-gc2' else .5,diagonal_normalization='point-weighted' if d['surface_scheme']=='lebedev-gc2' else 'legacy-scalar',qualification='experimental quadrature; not production-calibrated' if d['surface_scheme']=='lebedev-gc2' or d.get('nonpolar') else 'GC1 reference; not production-calibrated')

def explicit_gradient(els,x,b,z,field,D,n,return_components=False):
    p=field.p; owner=field.cav.owner; w=field.w; r=field.cav.r; shift=field.cav.shift; s=field.s; f=field.f; B=field.res.block
    area=field.area_G.copy(); zero=np.zeros_like(x)
    if f==0:
        parts=dict(electronic=zero.copy(),nuclear=zero.copy(),interaction=zero.copy(),exposure=zero.copy(),area=area)
    else:
        state=field.reaction_state(D) if isinstance(field,SolvationField) else solve_state(field,D)
        q,err=state.charge,state.residual
        emit(field.res,'SOLVENT_GRADIENT_ELECTRONIC_BEGIN',points=len(p),residual=err)
        ge=electron_gradient(x,*b,p,s,owner,q,D,block=B,res=field.res,progress=lambda done,total:emit(field.res,'SOLVENT_GRADIENT_ELECTRONIC_PROGRESS',done=done,total=total))
        emit(field.res,'SOLVENT_GRADIENT_ELECTRONIC_COMPLETE')
        gn=zero.copy(); gi=zero.copy(); gx=zero.copy()
        for a in range(len(x)):
            delta=p-x[a];dist=np.linalg.norm(delta,axis=1);vv=(q*z[a]*radial_derivative(dist,s))[:,None]*delta/np.maximum(dist[:,None],1e-100);np.add.at(gn,owner,vv);gn[a]-=vv.sum(0)
        if field.cav.scheme == 'sc01':
            from surface_sc01 import interaction, exposure
            gi = interaction(p,s,q,f,field.cav.n)
            diag = field.cav.penalty
        else:
            exposure = exposure_block
            for k in range(0,len(p),B):
                stop=min(k+B,len(p));delta=p[k:stop,None]-p[None,:];dist=np.linalg.norm(delta,axis=-1);sig=np.sqrt(s[k:stop,None]**2+s[None,:]**2);vv=(q[k:stop,None]*q[None,:]/f*radial_derivative(dist,sig))[:,:,None]*delta/np.maximum(dist[:,:,None],1e-100);np.add.at(gi,owner[k:stop],vv.sum(1))
            diag=1/np.sqrt(np.pi)/s+shift/r[owner]
        for k in range(0,len(p),B):
            ix=slice(k,k+B);_,dw=exposure(x,r,p[ix],owner[ix],field.cav.width,derivative=True);gx+=np.einsum('p,pak->ak',(-.5/f*q*q*diag/w**2)[ix],dw,optimize=True)
        parts=dict(electronic=ge,nuclear=gn,interaction=gi,exposure=gx,area=area)
    G=sum(parts.values()); emit(field.res,'SOLVENT_GRADIENT_COMPONENTS',**{k+'_norm_Eh_per_bohr':float(np.linalg.norm(v)) for k,v in parts.items()})
    return (G,parts) if return_components else G
