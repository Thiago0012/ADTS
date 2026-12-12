"""General fixed-chart differential multifidelity adapter, uses the unchanged R1 GP.
Low/high callbacks return (energy, gradient) in the SAME units/chart.
A model prediction never certifies a stationary point.
"""
import numpy as np
from gp_reference import GP
class DeltaModel:
 def __init__(self,low,high,scales=((.35,.04),(1.3,.06))):
  self.low=low;self.high=high;self.scales=scales;self.data={};self.model=None;self.calibration=None
 def observe(self,q):
  q=np.asarray(q,float).ravel();key=tuple(q)
  if key not in self.data:
   e,g=self.high(q);l,h=self.low(q);g=np.asarray(g,float).ravel();h=np.asarray(h,float).ravel()
   if g.shape!=q.shape or h.shape!=q.shape or not np.isfinite(np.r_[q,e,l,g,h]).all():raise ValueError('Invalid paired observation')
   self.data[key]=(float(e-l),g-h);self.model=None;self.calibration=None
  return self.data[key]
 def fit(self):
  if not self.data:raise ValueError('No observations')
  self.X=np.array(list(self.data));E,G=zip(*self.data.values());self.model=GP(self.X,np.array(E),np.array(G),self.scales);return self
 def predict(self,q):
  q=np.asarray(q,float).ravel()
  if self.model is None:raise RuntimeError('Fit required')
  l,g=self.low(q);pred=self.model.predict(q);return dict(energy=float(l+pred[0]),gradient=(np.asarray(g)+pred[1:]).tolist(),sigma_energy=float(self.model.std(q)[0]),nearest_distance=float(np.min(np.linalg.norm(self.X-q,axis=1))),reference_eligible=False)
 def check(self,holdout,energy_tol,gradient_tol,radius):
  # Independent audit supplied by caller; no probabilistic guarantee.
  if energy_tol<=0 or gradient_tol<=0 or radius<=0:raise ValueError('Positive thresholds required')
  rows=[]
  for q,e,g in holdout:
   q=np.asarray(q,float).ravel()
   if tuple(q) in self.data:raise ValueError('Calibration overlaps training')
   p=self.predict(q);rows.append(dict(q=q.tolist(),error_E=abs(p['energy']-e),error_g=float(np.linalg.norm(np.array(p['gradient'])-g)),distance=p['nearest_distance']))
  if not rows:raise ValueError('Empty validation')
  self.calibration=dict(rows=rows,passes=all(r['error_E']<=energy_tol and r['error_g']<=gradient_tol and r['distance']<=radius for r in rows),radius=radius,energy_tol=energy_tol,gradient_tol=gradient_tol)
  return self.calibration
