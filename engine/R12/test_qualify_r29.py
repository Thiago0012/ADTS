"""Contract tests using synthetic E/g only; not molecular evidence."""
import numpy as np
from qualify_r29 import select,PROFILES,atom_error
x=np.array([[0.,0.,0.],[0.,0.,1.]])
def f(els,y,**kw):return {'E':float(np.sum(y*y))},2*y
kw={'method':'pbe'}
r=select(('H','H'),x,kw,displacements=0,evaluator=f);assert r['selected_grid']==PROFILES[0] and r['profiles'][0]['is_reference'] and not r['profiles'][0]['passed'];print('exact covariant case and independent reference: PASS')
def bad(els,y,**kw):
 E,g=f(els,y,**kw);g=g+np.array([.001,0.,0.]);return E,g
r=select(('H','H'),x,kw,displacements=0,evaluator=bad);assert r['selected_grid'] is None;print('reference fails rotation: PASS')
def bias(els,y,**kw):
 E,g=f(els,y,**kw);return E,g*(1 if kw['grid']==PROFILES[-1] else 1.0001)
r=select(('H','H'),x,kw,displacements=0,evaluator=bias);assert r['selected_grid'] is None;print('all candidates fail reference; no self-approval: PASS')
try:select(('H','H'),x,kw,rotations=1,evaluator=f)
except ValueError:print('single rotation rejected: PASS')
else:raise AssertionError('single rotation allowed')
assert np.isclose(atom_error([[0,0,0]],[[1,1,1]]),np.sqrt(3));print('rotation-invariant vector norm: PASS')
