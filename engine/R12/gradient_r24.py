"""Consistent derivative of R24 corrected PES; one native SCF per E/g."""
import numpy as np
from gradient_r23 import gradient as base_gradient,gradient_tile
from dispersion_r24 import specification,evaluate,corrected

def gradient(els,x,charge=0,mult=1,name='sto-3g',method='pbe0',on_scf=None,*,dispersion='none',dispersion_s6=None,dispersion_atm=False,**kw):
    spec=specification(method,kw.get('ax',.25),dispersion,dispersion_s6,dispersion_atm)
    e,dg=evaluate(els,x,spec)
    callback=None if on_scf is None else lambda out,P:on_scf(corrected(out,spec,e),P)
    out,g=base_gradient(els,x,charge,mult,name,method,on_scf=callback,**kw)
    if dispersion=='none':return out,g
    out=corrected(out,spec,e);g=g+dg;x=np.asarray(x,float)
    out['gradient_components']['dispersion']=dg.tolist();out['gradient_norm']=float(np.linalg.norm(g))
    a=out['gradient_diagnostics'];a['component_norms_Eh_per_bohr']['dispersion']=float(np.linalg.norm(dg));a['net_gradient_Eh_per_bohr']=g.sum(0).tolist();a['net_gradient_norm_Eh_per_bohr']=float(np.linalg.norm(g.sum(0)));a['net_torque_Eh']=np.cross(x-x.mean(0),g).sum(0).tolist()
    out['gradient_kind']+=' + geometry_only_dispersion';return out,g
