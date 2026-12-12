"""Analytic restricted PBE/PBE0 gas gradients, optional D2 and smooth continuum. Experimental solvent derivatives."""
import numpy as np
from engine_r5 import scf,basis
from basis_data import Z
from gradient_integrals_r5 import electronic_grad
from grid_gradient_r5 import grid_gradient
from dispersion_r5 import d2
from smooth_solvent_r4 import SmoothField

def gradient(els,x,charge=0,name='sto-3g',method='pbe0',grid=(25,10,20),ax=.25,dielectric=None,surface_n=74,dispersion=None,solv_step=.001,solvent_derivative="analytic",area_gamma=None,mult=1,unrestricted=False,omega=.3):
 if method not in ('pbe','pbe0','lc-lda-pbec'):raise ValueError('Analytical gradient only PBE/PBE0/LC prototype')
 x=np.asarray(x,float).reshape(-1,3);b=basis(tuple(els),name);z=np.array([Z[e] for e in els],float)
 out,d=scf(els,x,charge,mult,name,method,details=True,screen=0.,grid=grid,ax=ax,dielectric=dielectric,surface_n=surface_n,unrestricted=unrestricted,omega=omega)
 W=np.zeros_like(d['S'])
 for n,C,eps in zip([out['na'],out['nb']],d['C'],d['eps']):W+=(C[:,:n]*eps[:n])@C[:,:n].T
 g=electronic_grad(x,z,*b,d['P'],W,ax if method=='pbe0' else 0.)
 if method=='lc-lda-pbec':g+=electronic_grad(x,z,*b,d['P'],W,1.,0.,omega,False)
 density=d['P'] if unrestricted else d['P'].sum(axis=0);exc,gxc=grid_gradient(x,b,density,grid,method,omega,ax,unrestricted);g+=gxc
 if abs(exc-d['xc'].compute(density)[0])>1e-8:raise RuntimeError('Grid energy mismatch')
 if dielectric is not None:
  D=d['P'].sum(axis=0)
  if solvent_derivative=='analytic':
   from solvent_gradient_r5 import explicit_gradient
   g+=explicit_gradient(els,x,b,z,d['field'],D,surface_n)
  elif solvent_derivative=='frozen-fd':
   gsol=np.empty(x.size)
   for i,v in enumerate(np.eye(x.size)*solv_step):
    e1=SmoothField(els,x+v.reshape(x.shape),b,z,dielectric,surface_n).compute(D)[0];e2=SmoothField(els,x-v.reshape(x.shape),b,z,dielectric,surface_n).compute(D)[0];gsol[i]=(e1-e2)/(2*solv_step)
   g+=gsol.reshape(x.shape)
  else:raise ValueError('Unknown solvent derivative')
  if area_gamma is not None:
   if not np.isfinite(area_gamma) or area_gamma<0:raise ValueError('Invalid area tension')
   from solvent_gradient_r5 import area
   S,gs=area(els,x,surface_n);out['area_nonpolar']=area_gamma*S;out['E']+=area_gamma*S;g+=area_gamma*gs
 elif area_gamma is not None:raise ValueError('Area term requires continuum')
 if dispersion is not None:
  e,gd=d2(els,x,dispersion);out['E']+=e;out['dispersion']=e;g+=gd
 out['gradient_kind']=('analytic_gas_plus_analytic_continuum' if solvent_derivative=='analytic' else 'analytic_gas_plus_frozen_density_numeric_solvent') if dielectric is not None else 'analytic_gas'
 return out,g
