"""Independent nuclear qualification; fast rejection is not a certificate.
Two complete stencils retained for final index, with a third if ambiguous.
"""
import numpy as np,copy,hashlib
from search_r9 import chart
from pes_r12 import hessian


def certificate(eg,x,gtol=1e-5,h=.003,ctol=1e-6,force=False,full_gradient_norm=None,expected=None):
    x=np.asarray(x,float);e,g=eg(x);gn=float(np.linalg.norm(g)) if full_gradient_norm is None else float(full_gradient_norm);d=len(x)
    c=dict(E=float(e),gradient_norm=gn,index=None,near_zero=None,stationary=False,kind='unconfirmed',hessian_audits=[],certification='not_performed_nonstationary',projected_gradient_norm=float(np.linalg.norm(g)),hessian_evaluations_requested=0)
    if gn>gtol and not force:return c,None
    if d==0:raise ValueError('No vibrational dimensions')
    A,a=hessian(eg,x,h);c['hessian_evaluations_requested']=2*d;c['hessian_audits'].append(dict(step=h,asymmetry=a))
    # Reject wrong-index candidates cheaply using a second, independent stencil
    # on one or two directions. Rayleigh evidence is only preliminary; never
    # assigned an index or used as a positive certificate.
    if not force and expected in ('minimum','index1') and d>=8:
        k=1 if expected=='minimum' else 2;w,U=np.linalg.eigh(A)
        if w[k-1]<-max(20*ctol,10*a):
            V=U[:,:k];Y=np.column_stack([(eg(x+h/2*v)[1]-eg(x-h/2*v)[1])/h for v in V.T]);D=V.T@Y;B=(D+D.T)/2;old=V.T@A@V;delta=float(np.linalg.norm(B-old,2));cut=max(ctol,2*delta,2*a,2*np.linalg.norm(D-D.T,2));c['hessian_evaluations_requested']+=2*k
            if np.max(np.linalg.eigvalsh(B))<-cut:
                c.update(certification='preliminary_wrong_index',negative_subspace_dimension=k,negative_subspace_eigenvalues=np.linalg.eigvalsh(B).tolist(),negative_subspace_cut=float(cut));return c,None
    for _ in range(2):
        h/=2;B,b=hessian(eg,x,h);w,V=np.linalg.eigh(B);err=float(np.linalg.norm(A-B,2));cut=max(ctol,2*err,2*a,2*b);near=int(np.sum(abs(w)<=cut));idx=int(np.sum(w<-cut));c['hessian_evaluations_requested']+=2*d;c['hessian_audits'].append(dict(step=h,asymmetry=b,delta=err,cut=cut))
        if near==0:break
        A,a=B,b
    stationary=bool(gn<=gtol and near==0)
    c.update(index=idx,near_zero=near,stationary=stationary,kind=('minimum' if idx==0 else 'index1' if idx==1 else 'higher_index') if stationary else 'unconfirmed',eigenvalues=w.tolist(),projected_hessian=B.tolist(),cut=cut,hessian_step_error=err,asymmetry=max(a,b),certification='independent_numerical_hessian',error_indicator_not_bound=True)
    return c,V[:,0]


def classify(o,x,m,gtol=1e-5,h=.003,ctol=1e-6,force=False,expected=None):
    x=np.asarray(x,float);m=np.asarray(m,float);E,g=o.eg(x);Q,V,s=chart(x,m)
    key=hashlib.sha256(x.tobytes()+m.tobytes()+repr((getattr(o,'pid',None),gtol,h,ctol)).encode()).hexdigest()
    cache=getattr(o,'_nuclear_cert_r22',None)
    if cache is None:cache={};o._nuclear_cert_r22=cache
    if key in cache:
        c,mode=copy.deepcopy(cache[key]);c['certificate_reused_exact']=True
        if hasattr(o,'event'):o.event('NUCLEAR_CERTIFICATE_REUSED',key=key,kind=c['kind'],scope='identical geometry masses protocol and tolerances')
        return c,mode
    if Q.shape[1]==0:raise ValueError('No internal vibrational coordinates')
    def eg(q):
        e,gg=o.eg(x+(Q@q).reshape(x.shape));return e,Q.T@gg.ravel()
    c,mode=certificate(eg,np.zeros(Q.shape[1]),gtol,h,ctol,force,float(np.linalg.norm(g)),expected)
    c['vibrational_dimension']=Q.shape[1];c['chart_bohr_per_sqrt_amu']=Q.tolist()
    if mode is not None:
        w,U=np.linalg.eigh(np.asarray(c['projected_hessian']));c['frequencies_cm1']=(np.sign(w)*np.sqrt(abs(w))*5140.487).tolist();c['normal_modes_cartesian_bohr_per_sqrt_amu']=(Q@U).T.reshape((-1,len(x),3)).tolist();mode=(Q@mode).reshape(x.shape)
    if c['stationary']:
        cache[key]=copy.deepcopy((c,mode));
        if len(cache)>32:cache.pop(next(iter(cache)))
    if hasattr(o,'event'):o.event('NUCLEAR_CLASSIFICATION',kind=c['kind'],index=c['index'],gradient_norm=c['gradient_norm'],E_Eh=E,near_zero=c['near_zero'],frequencies_cm1=c.get('frequencies_cm1',[]),hessian_step_error=c.get('hessian_step_error'),certification=c['certification'],hessian_cut=c.get('cut'),hessian_asymmetry=c.get('asymmetry'),hessian_evaluations_requested=c['hessian_evaluations_requested'],projected_gradient_norm=c['projected_gradient_norm'],vibrational_dimension=c['vibrational_dimension'])
    return c,mode
