"""Full numerical nuclear derivatives with independent step and surface grids.
Returns exploratory diagnostics only. No automatic production TS approval.
"""
import numpy as np
from engine_r4 import scf

def gradient_audit(el,x,charge=0,mult=1,basis='sto-3g',method='hf',eps=78.4,grids=(200,400),steps=(.002,.001),budget=200):
 x=np.asarray(x,float).reshape(-1,3);v=x.ravel();calls=0;cache={};rows=[]
 if len(grids)!=2 or len(steps)!=2 or min(grids)<24 or min(steps)<=0 or grids[0]>=grids[1] or steps[0]<=steps[1]:raise ValueError('Need two increasing surface resolutions and decreasing steps')
 def e(y,n):
  nonlocal calls
  key=(n,y.tobytes())
  if key not in cache:
   if calls>=budget:raise RuntimeError('SCF evaluation budget exhausted')
   calls+=1;cache[key]=scf(el,y,charge,mult,basis,method,dielectric=eps,surface_n=n)['E']
  return cache[key]
 for n in grids:
  for h in steps:
   G=np.array([(e(v+d,n)-e(v-d,n))/(2*h) for d in h*np.eye(len(v))]).reshape(x.shape);rows.append(dict(n=n,step=h,gradient=G.tolist(),translation_norm=float(np.linalg.norm(G.sum(axis=0))),torque_norm=float(np.linalg.norm(np.cross(x-x.mean(axis=0),G).sum(axis=0)))))
 gs=[np.array(r['gradient']) for r in rows];de=abs(e(v,grids[1])-e(v,grids[0]))*627.509474;ds=float(np.max(abs(gs[3]-gs[2])));dg=float(np.max(abs(gs[3]-gs[1])));return dict(rows=rows,energy_grid_difference_kcal=de,gradient_step_difference=ds,gradient_grid_difference=dg,evaluations=calls,numerical_gate=bool(de<=.1 and ds<=1e-5 and dg<=5e-4),reference_eligible=False,reason='Experimental electrostatic continuum; numerical gate is not chemical accuracy or an IRC certification')
