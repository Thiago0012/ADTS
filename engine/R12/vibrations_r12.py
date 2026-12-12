"""Independent mass-weighted nuclear certification with adaptive FD step.
Numerical indicators, not rigorous error bounds on the exact Hessian.
"""
import numpy as np
from search_r9 import chart
from pes_r12 import certificate

def classify(o,x,m,gtol=1e-5,h=.003,ctol=1e-6):
 x=np.asarray(x,float);E,g=o.eg(x);Q,V,s=chart(x,m)
 if Q.shape[1]==0:raise ValueError('No internal vibrational coordinates')
 def eg(q):
  e,g=o.eg(x+(Q@q).reshape(x.shape));return e,Q.T@g.ravel()
 c,mode=certificate(eg,np.zeros(Q.shape[1]),gtol,h,ctol);c['projected_gradient_norm']=c['gradient_norm'];c['gradient_norm']=float(np.linalg.norm(g));c['stationary']=bool(c['gradient_norm']<=gtol and c['near_zero']==0);c['kind']=c['kind'] if c['stationary'] else 'unconfirmed';c['frequencies_cm1']=(np.sign(c['eigenvalues'])*np.sqrt(np.abs(c['eigenvalues']))*5140.487).tolist();c['vibrational_dimension']=Q.shape[1];c['chart_bohr_per_sqrt_amu']=Q.tolist();
 if hasattr(o,'event'):o.event('NUCLEAR_CLASSIFICATION',kind=c['kind'],index=c['index'],gradient_norm=c['gradient_norm'],E_Eh=E,near_zero=c['near_zero'],frequencies_cm1=c['frequencies_cm1'],hessian_step_error=c['hessian_step_error'])
 return c,(Q@mode).reshape(x.shape)
