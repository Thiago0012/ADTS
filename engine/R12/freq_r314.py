"""ADTS R31.4 FREQ Q01. Nuclear harmonic analysis, experimental, no backend changes.
Coordinates bohr, masses unified atomic mass units (u), energies Hartree.
Hessian in fixed mass-weighted chart: Eh/(bohr^2 u). No chemical/IRC certificate.
"""
from dataclasses import dataclass
import numpy as np
from scipy.constants import physical_constants, c, pi, atomic_mass
from hess_r314 import hvp, sym

CM = np.sqrt(physical_constants['Hartree energy'][0] /
             (atomic_mass * physical_constants['Bohr radius'][0]**2))/(2*pi*c*100)

@dataclass
class Chart:
    x: np.ndarray
    masses: np.ndarray
    scale: np.ndarray
    rigid: np.ndarray
    internal: np.ndarray
    rotational_rank: int
    ratio: float
    geometry_status: str

    @property
    def Q(self):
        return self.internal/self.scale[:,None]


def chart(x, masses, linear_tol=1e-10, ambiguous_tol=1e-5):
    x=np.asarray(x,float);m=np.asarray(masses,float)
    if x.ndim!=2 or x.shape[1]!=3 or len(x)<2 or m.shape!=(len(x),) or not np.isfinite(x).all() or not np.isfinite(m).all() or np.any(m<=0):
        raise ValueError('finite molecular coordinates and positive masses required')
    if not 0<linear_tol<ambiguous_tol<1:raise ValueError('invalid rank tolerances')
    if min(np.linalg.norm(x[i]-x[j]) for i in range(len(x)) for j in range(i))<1e-8:
        raise ValueError('coincident nuclei')
    s=np.repeat(np.sqrt(m),3);z=x-np.average(x,axis=0,weights=m)
    trans=s[:,None]*np.tile(np.eye(3),(len(x),1))/np.sqrt(m.sum())
    rot=s[:,None]*np.column_stack([np.cross(v,z).ravel() for v in np.eye(3)])
    rot-=trans@(trans.T@rot)
    U,w,_=np.linalg.svd(rot,full_matrices=False)
    if w[0]<=1e-12:raise ValueError('undefined rotational space')
    ratio=float(w[-1]/w[0]);r=2 if ratio<=linear_tol else 3
    status='linear_numerical' if r==2 else 'near_linear_ambiguous' if ratio<ambiguous_tol else 'nonlinear'
    R=np.column_stack((trans,U[:,:r]));B,_=np.linalg.qr(R,mode='complete')
    return Chart(x.copy(),m.copy(),s,B[:,:3+r],B[:,3+r:],r,ratio,status)


def signed_cm(w):
    w=np.asarray(w,float);return CM*np.sign(w)*np.sqrt(np.abs(w))


def _finite_nonnegative(x,name):
    x=float(x)
    if not np.isfinite(x) or x<0:raise ValueError('invalid '+name)
    return x


def analyze_projected(ch, H, gradient, *, Q=None, evidence='model_only', error=None,
                      gradient_error=None, gtol=1e-5, ctol=1e-6):
    """H is in a mass-orthonormal, full vibrational chart, never Cartesian.
    evidence: model_only / empirical_complete / conditional_bound.
    error is a heuristic indicator or a justified global operator bound respectively.
    Bounds apply only to this geometry, protocol, electronic root and fixed chart.
    A user-provided conditional bound is NOT independently established here.
    """
    gtol=_finite_nonnegative(gtol,'gtol');ctol=_finite_nonnegative(ctol,'ctol')
    g=np.asarray(gradient,float);H=np.asarray(H,float);d=ch.internal.shape[1]
    Q=ch.Q if Q is None else np.asarray(Q,float)
    if g.shape!=ch.x.shape or not np.isfinite(g).all() or H.shape!=(d,d) or not np.isfinite(H).all() or Q.shape!=(3*len(ch.x),d) or not np.isfinite(Q).all():raise ValueError('invalid gradient, Hessian or chart dimensions')
    V=ch.scale[:,None]*Q
    metric=float(np.linalg.norm(V.T@V-np.eye(d),2));leak=float(np.linalg.norm(ch.rigid.T@V,2))
    if max(metric,leak)>1e-8:raise ValueError('chart is not the full orthonormal vibrational space')
    if evidence not in ('model_only','empirical_complete','conditional_bound'):raise ValueError('unknown evidence')
    if evidence!='model_only' and error is None:raise ValueError('missing error information')
    if error is not None:error=_finite_nonnegative(error,'spectral error')
    if gradient_error is not None:gradient_error=_finite_nonnegative(gradient_error,'gradient error')
    asym=float(np.linalg.norm(H-H.T,2));A=sym(H);w,Z=np.linalg.eigh(A)
    if evidence=='conditional_bound' and asym>1e-12*max(1.,np.linalg.norm(A,2)):
        raise ValueError('conditional bound requires symmetric Hessian')
    num=float(32*np.finfo(float).eps*d*max(1.,np.linalg.norm(A,2)))
    delta=None if evidence=='model_only' else max(error,asym,num)
    mw=V@Z;cart=Q@Z
    gn=float(np.linalg.norm(g));gproj=float(np.linalg.norm(Q.T@g.ravel()))
    stat=gn<=gtol and (gradient_error is None or gn+gradient_error<=gtol)
    # No promotion of a conditional claim without an explicit gradient error bound.
    if evidence=='conditional_bound' and gradient_error is None:stat=False
    neg=pos=None;unknown=d;intervals=None;freq_intervals=None;index=None
    if delta is not None:
        lo=w-delta;hi=w+delta
        neg=int(np.sum(hi < -ctol));pos=int(np.sum(lo > ctol));unknown=d-neg-pos
        intervals=np.column_stack((lo,hi));freq_intervals=signed_cm(intervals)
        if unknown==0:index=neg
    kind='unconfirmed';status='model_only'
    if not stat:status='nonstationary_or_unbounded_gradient'
    elif ch.geometry_status=='near_linear_ambiguous':status='geometry_rank_ambiguous'
    elif index is not None:
        status=evidence;kind='minimum' if index==0 else 'index1' if index==1 else 'higher_index'
    elif evidence!='model_only':status='spectral_ambiguity'
    residual=float(np.linalg.norm(A@Z-Z*w,2))
    relative=residual/max(np.linalg.norm(A,2),np.finfo(float).tiny)
    orth=float(np.linalg.norm(mw.T@mw-np.eye(d),2))
    if max(relative,orth,leak,metric)>1e-10:
        status='normal_mode_quality_failure'
        kind='unconfirmed'
    # A negative Ritz value alone is never positive certification.
    # Provide unstable direction only after classification, normalized in mass metric.
    mode=cart[:,0].reshape(ch.x.shape) if kind=='index1' else None
    groups=[];start=0;gap=2*delta if delta is not None else 0.
    for i in range(1,d+1):
        if i==d or w[i]-w[i-1]>max(gap,num):
            groups.append([start,i]);start=i
    participation=(mw.reshape(len(ch.x),3,d)**2).sum(axis=1)
    return dict(kind=kind,status=status,index=index if kind!='unconfirmed' else None,
                spectral_index=index,stationary=bool(stat),gradient_norm=gn,projected_gradient_norm=gproj,
                gradient_error=gradient_error,geometry_status=ch.geometry_status,rotation_ratio=ch.ratio,
                rigid_dimension=ch.rigid.shape[1],dimension=d,evidence=evidence,
                error_indicator=delta,global_bound=delta if evidence=='conditional_bound' else None,
                eigenvalues=w,frequencies_cm1=signed_cm(w),eigenvalue_intervals=intervals,
                frequency_intervals_cm1=freq_intervals,negative_resolved=neg,positive_resolved=pos,unresolved=unknown,
                mode_clusters=groups,mass_weighted_modes=mw,cartesian_modes=cart,unstable_mode=mode,
                atomic_participation=participation,metric_error=metric,rigid_leakage=leak,
                asymmetry=asym,eigensolver_residual=residual,
                relative_residual=relative,orthogonality_error=orth,
                frequency_magnitude_Hz=np.abs(signed_cm(w))*100*c,imaginary=w<0,
                conversion_cm1=CM,ctol=ctol,gtol=gtol,
                scope='local nuclear harmonic evidence; not electronic stability, physical accuracy or IRC connectivity')


def analyze_cartesian(ch,Hcart,gradient,*,rigid_tol=None,cartesian_error=None,**kwargs):
    """Cartesian input Eh/bohr^2. Error keyword refers to projected units, NOT raw Hcart."""
    H=np.asarray(Hcart,float);n=ch.x.size
    if H.shape!=(n,n) or not np.isfinite(H).all():raise ValueError('invalid Cartesian Hessian')
    A=H/ch.scale[:,None]/ch.scale[None,:]
    if cartesian_error is not None:
        if kwargs.get('error') is not None:raise ValueError('specify one error coordinate system')
        kwargs['error']=_finite_nonnegative(cartesian_error,'Cartesian error')*np.linalg.norm(ch.Q,2)**2
    if 'Q' in kwargs:raise ValueError('Cartesian analysis uses the chart of this isotope')
    out=analyze_projected(ch,ch.internal.T@A@ch.internal,gradient,**kwargs)
    out['raw_rigid_action']=float(np.linalg.norm(A@ch.rigid,2))
    out['raw_cartesian_asymmetry']=float(np.linalg.norm(A-A.T,2))
    # Ward identities for a rigid-invariant energy: H t=0, H (a cross x)=a cross g.
    # Use normalized rotational directions and retain only the declared rank.
    g=np.asarray(gradient,float);z=ch.x-np.average(ch.x,axis=0,weights=ch.masses)
    T=ch.scale[:,None]*np.tile(np.eye(3),(len(z),1))/np.sqrt(ch.masses.sum())
    R=ch.scale[:,None]*np.column_stack([np.cross(v,z).ravel() for v in np.eye(3)])
    U,s,Vt=np.linalg.svd(R,full_matrices=False);r=ch.rotational_rank
    G=np.column_stack([np.cross(v,g).ravel() for v in np.eye(3)])/ch.scale[:,None]
    expected=(G@Vt[:r,:].T)/s[:r]
    ward=max(np.linalg.norm(A@T,2),np.linalg.norm(A@U[:,:r]-expected,2))
    out['raw_rigid_covariance_residual']=float(ward)
    out['net_force_norm']=float(np.linalg.norm(g.sum(axis=0)))
    out['torque_norm']=float(np.linalg.norm(np.cross(z,g).sum(axis=0)))
    if rigid_tol is not None:
        rigid_tol=_finite_nonnegative(rigid_tol,'rigid covariance tolerance')
        if max(ward,out['raw_cartesian_asymmetry'])>rigid_tol:
            out.update(kind='unconfirmed',index=None,unstable_mode=None,status='raw_hessian_rigid_or_symmetry_failure')
    return out


def compare_subspaces(a,b):
    """Same Cartesian mass metric, atom mapping and orientation required; basis-invariant.
    Inputs are orthonormal mass-weighted mode columns. No implicit alignment.
    """
    A=np.asarray(a,float);B=np.asarray(b,float)
    if A.ndim!=2 or A.shape!=B.shape or A.shape[1]<1 or not np.isfinite(A).all() or not np.isfinite(B).all():raise ValueError('matching finite subspaces required')
    k=A.shape[1]
    if max(np.linalg.norm(A.T@A-np.eye(k),2),np.linalg.norm(B.T@B-np.eye(k),2))>1e-8:raise ValueError('orthonormal columns required')
    s=np.clip(np.linalg.svd(A.T@B,compute_uv=False),0.,1.)
    return dict(singular_values=s,projector_distance=float(np.linalg.norm(A@A.T-B@B.T,2)),max_angle_deg=float(np.degrees(np.arccos(s[-1]))))


def bond_response(ch,mode,pairs):
    """Signed infinitesimal bond-length response per unit mass-weighted displacement.
    Mode sign arbitrary; not a proof of connectivity. No guessed bond graph.
    """
    u=np.asarray(mode,float).reshape(ch.x.shape)
    if not np.isfinite(u).all() or abs(np.linalg.norm(ch.scale*u.ravel())-1)>1e-8:raise ValueError('mass-normalized mode required')
    out=[]
    for i,j in pairs:
        if not 0<=i<len(ch.x) or not 0<=j<len(ch.x) or i==j:raise ValueError('invalid atom pair')
        r=ch.x[i]-ch.x[j];out.append(dict(i=int(i),j=int(j),derivative=float(r@(u[i]-u[j])/np.linalg.norm(r))))
    return out


def empirical_from_oracle(o,x,masses,*,h=.003,gtol=1e-5,ctol=1e-6,max_stencils=5,critical=True):
    """Molecular adapter to the shared fixed-chart HESS reference."""
    from hess_r314 import complete_stencils
    ch=chart(x,masses)
    Q=ch.Q
    samples=[]
    def evaluate(z):
        e,g=o.eg(z)
        g=np.asarray(g,float)
        if not np.isfinite(e) or g.shape!=ch.x.shape or not np.isfinite(g).all():
            raise ValueError('invalid oracle output')
        samples.append(dict(x=z.copy(),E=float(e),g=g.copy()))
        return float(e),g
    E,g=evaluate(ch.x)
    data=dict(E=E,gradient_norm=float(np.linalg.norm(g)),masses_u=ch.masses,
              geometry_bohr=ch.x,chart_Q=Q,samples=samples,schema='Q01-v1',
              units='Eh, bohr, u; h in bohr sqrt(u); H in Eh/(bohr^2 u)',
              conversion_cm1=CM,gtol=gtol,ctol=ctol)
    if np.linalg.norm(g)>_finite_nonnegative(gtol,'gtol') or ch.geometry_status=='near_linear_ambiguous':
        return dict(**data,kind='unconfirmed',index=None,oracle_requests=1,
                    status='nonstationary' if np.linalg.norm(g)>gtol else 'geometry_rank_ambiguous')
    def reduced(q):
        e,gg=evaluate(ch.x+(Q@q).reshape(ch.x.shape))
        return e,Q.T@gg.ravel()
    ref=complete_stencils(reduced,E,Q.T@g.ravel(),h=h,ctol=ctol,max_stencils=max_stencils,critical=critical)
    out=analyze_projected(ch,ref['H'],g,evidence='empirical_complete' if not ref['reason'] else 'model_only',
                          error=ref['indicator'],gtol=gtol,ctol=ctol)
    if ref['reason']:
        out.update(status=ref['reason'],error_indicator=ref['indicator'])
    out.update(data,oracle_requests=len(samples),audits=ref['audits'],projected_hessian=ref['H'])
    return out


def spectrum_ok(certificate):
    """Q01 spectral interchange check. Never substitutes for electronic QC."""
    try:
        a=certificate
        w=np.asarray(a['eigenvalues'],float)
        f=np.asarray(a['frequencies_cm1'],float)
        d=a['dimension']
        delta=float(a['error_indicator'])
        if w.shape!=(d,) or d<1 or f.shape!=w.shape or not np.isfinite([*w,*f,delta]).all():return False
        if not (a['stationary'] and a['evidence'] in ('empirical_complete','conditional_bound')
                and a['status']==a['evidence'] and delta>=0 and a['unresolved']==0):return False
        index=int(np.sum(w<0))
        return bool(a['index']==index and a['kind']==('minimum' if not index else 'index1' if index==1 else 'higher_index')
                    and np.all(np.abs(w)>delta+a['ctol']) and np.allclose(f,signed_cm(w),rtol=1e-9,atol=1e-6))
    except (KeyError,ValueError,TypeError,OverflowError):
        return False


def negative_subspace(U,Y,errors,ctol=1e-6):
    """One-sided conditional index lower bound via min-max (not a full spectrum).
    U orthonormal; errors[j] must bound ||Y[:,j]-H@U[:,j]|| in chart units.
    A k-dimensional strictly negative subspace proves at least k negative modes,
    NOT exactly k. No bound => no conditional rejection; use full HESS fallback.
    """
    U=np.asarray(U,float);Y=np.asarray(Y,float);e=np.asarray(errors,float)
    ctol=_finite_nonnegative(ctol,'ctol')
    if U.ndim!=2 or not 0<U.shape[1]<=U.shape[0] or Y.shape!=U.shape or e.shape!=(U.shape[1],) or not np.isfinite(U).all() or not np.isfinite(Y).all() or not np.isfinite(e).all() or np.any(e<0):raise ValueError('invalid subspace')
    if np.linalg.norm(U.T@U-np.eye(U.shape[1]),2)>1e-10:raise ValueError('orthonormal directions required')
    w=np.linalg.eigvalsh(sym(U.T@Y));delta=float(np.linalg.norm(e))
    # Conditional mathematical bound; finite arithmetic is not interval-certified.
    return dict(negative_lower_bound=int(np.sum(w+delta < -ctol)),ritz_eigenvalues=w,
                error_bound=delta,exact_index=None,scope='conditional lower bound only')
