"""R27 candidate dispatcher: existing R24 methods and bounded LC reference."""
import numpy as np
from engine_r28 import scf as base_scf
from gradient_r28 import gradient as base_gradient
from dispersion_r24 import specification as ds,evaluate,corrected

def old_scf(elements,x,charge=0,mult=1,name='sto-3g',method='hf',*,dispersion='none',dispersion_s6=None,dispersion_atm=False,**kw):
    spec=ds(method,kw.get('ax',.25),dispersion,dispersion_s6,dispersion_atm)
    if dispersion!='none' and kw.get('ghost') is not None:raise ValueError('Dispersion with ghosts not supported')
    e,_=evaluate(elements,x,spec);r=base_scf(elements,x,charge,mult,name,method,**kw)
    if kw.get('details',False):return corrected(r[0],spec,e),r[1]
    return corrected(r,spec,e)

def old_gradient(els,x,charge=0,mult=1,name='sto-3g',method='pbe0',on_scf=None,*,dispersion='none',dispersion_s6=None,dispersion_atm=False,**kw):
    spec=ds(method,kw.get('ax',.25),dispersion,dispersion_s6,dispersion_atm);e,dg=evaluate(els,x,spec)
    cb=None if on_scf is None else lambda out,P:on_scf(corrected(out,spec,e),P)
    out,g=base_gradient(els,x,charge,mult,name,method,on_scf=cb,**kw)
    if dispersion=='none':return out,g
    out=corrected(out,spec,e);g=g+dg;x=np.asarray(x,float)
    out['gradient_components']['dispersion']=dg.tolist();out['gradient_norm']=float(np.linalg.norm(g));a=out['gradient_diagnostics'];a['component_norms_Eh_per_bohr']['dispersion']=float(np.linalg.norm(dg));a['net_gradient_Eh_per_bohr']=g.sum(0).tolist();a['net_gradient_norm_Eh_per_bohr']=float(np.linalg.norm(g.sum(0)));a['net_torque_Eh']=np.cross(x-x.mean(0),g).sum(0).tolist();out['gradient_kind']+=' + geometry_only_dispersion';return out,g

from engine_r26 import scf as lc_scf,model
from gradient_r26 import gradient as lc_gradient
from dispersion_r24 import specification as old_spec

def specification(method,ax=.25,dispersion='none',dispersion_s6=None,dispersion_atm=False,omega=.3):
 if method!='lc-lda-pbec':return old_spec(method,ax,dispersion,dispersion_s6,dispersion_atm)
 if dispersion!='none' or dispersion_s6 is not None or dispersion_atm:raise ValueError('LC reference does not support dispersion')
 return model(method,ax,omega)

def scf(els,x,charge=0,mult=1,name='sto-3g',method='hf',*,dispersion='none',dispersion_s6=None,dispersion_atm=False,**kw):
 if method!='lc-lda-pbec':return old_scf(els,x,charge,mult,name,method,dispersion=dispersion,dispersion_s6=dispersion_s6,dispersion_atm=dispersion_atm,**kw)
 specification(method,kw.get('ax',.25),dispersion,dispersion_s6,dispersion_atm,kw.get('omega',.3))
 return lc_scf(els,x,charge,mult,name,method,**kw)

def gradient(els,x,charge=0,mult=1,name='sto-3g',method='pbe0',on_scf=None,*,dispersion='none',dispersion_s6=None,dispersion_atm=False,**kw):
 if method!='lc-lda-pbec':return old_gradient(els,x,charge,mult,name,method,on_scf=on_scf,dispersion=dispersion,dispersion_s6=dispersion_s6,dispersion_atm=dispersion_atm,**kw)
 specification(method,kw.get('ax',.25),dispersion,dispersion_s6,dispersion_atm,kw.get('omega',.3))
 return lc_gradient(els,x,charge,mult,name,method,on_scf=on_scf,**kw)
