"""Stationarity gate and independent mass-weighted numerical Hessian audit."""
import numpy as np
from search_r9 import chart
from pes_r12 import hessian


def certificate(eg,x,gtol=1e-5,h=.003,ctol=1e-6,force=False,full_gradient_norm=None):
    x=np.asarray(x,float);e,g=eg(x);gn=float(np.linalg.norm(g)) if full_gradient_norm is None else float(full_gradient_norm)
    c=dict(E=float(e),gradient_norm=gn,index=None,near_zero=None,stationary=False,kind='unconfirmed',hessian_audits=[],certification='not_performed_nonstationary',projected_gradient_norm=float(np.linalg.norm(g)))
    if gn>gtol and not force:return c,None
    if len(x)==0:raise ValueError('No vibrational dimensions')
    A,a=hessian(eg,x,h);B,b=hessian(eg,x,h/2);w,V=np.linalg.eigh(B);err=float(np.linalg.norm(A-B,2));cut=max(ctol,2*err,2*a,2*b);near=int(np.sum(abs(w)<=cut));idx=int(np.sum(w<-cut));stationary=bool(gn<=gtol and near==0)
    c.update(index=idx,near_zero=near,stationary=stationary,kind=('minimum' if idx==0 else 'index1' if idx==1 else 'higher_index') if stationary else 'unconfirmed',eigenvalues=w.tolist(),projected_hessian=B.tolist(),cut=cut,hessian_step_error=err,asymmetry=max(a,b),hessian_audits=[dict(step=h,asymmetry=a),dict(step=h/2,asymmetry=b,delta=err,cut=cut)],certification='two_step_numerical_hessian',hessian_evaluations_requested=4*len(x))
    return c,V[:,0]


def classify(o,x,m,gtol=1e-5,h=.003,ctol=1e-6,force=False):
    x=np.asarray(x,float);E,g=o.eg(x);Q,V,s=chart(x,m)
    if Q.shape[1]==0:raise ValueError('No internal vibrational coordinates')
    def eg(q):
        e,gg=o.eg(x+(Q@q).reshape(x.shape));return e,Q.T@gg.ravel()
    c,mode=certificate(eg,np.zeros(Q.shape[1]),gtol,h,ctol,force,float(np.linalg.norm(g)))
    c['vibrational_dimension']=Q.shape[1];c['chart_bohr_per_sqrt_amu']=Q.tolist()
    if mode is not None:
        w,U=np.linalg.eigh(np.asarray(c['projected_hessian']));c['frequencies_cm1']=(np.sign(w)*np.sqrt(abs(w))*5140.487).tolist();c['normal_modes_cartesian_bohr_per_sqrt_amu']=(Q@U).T.reshape((-1,len(x),3)).tolist()
    if hasattr(o,'event'):o.event('NUCLEAR_CLASSIFICATION',kind=c['kind'],index=c['index'],gradient_norm=c['gradient_norm'],E_Eh=E,near_zero=c['near_zero'],frequencies_cm1=c.get('frequencies_cm1',[]),hessian_step_error=c.get('hessian_step_error'),certification=c['certification'],hessian_cut=c.get('cut'),hessian_asymmetry=c.get('asymmetry'),hessian_evaluations_requested=c.get('hessian_evaluations_requested',0),projected_gradient_norm=c['projected_gradient_norm'],vibrational_dimension=c['vibrational_dimension'])
    return c,None if mode is None else (Q@mode).reshape(x.shape)
