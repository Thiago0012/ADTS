"""Mesh convergence monitor on a set of fixed geometries; no mixing of protocols during optimization.
Evaluate each geometry on each grid, compare relative energies and optional full Cartesian gradients.
"""
import numpy as np
K=627.509474

def audit(evaluator,geometries,levels,energy_tol=.1,grad_tol=5e-4,require_gradient=True):
    if len(levels)<2 or any(b<=a for a,b in zip(levels,levels[1:])):raise ValueError('Need increasing resolutions')
    if len(geometries)<1 or energy_tol<=0 or grad_tol<=0:raise ValueError('Invalid audit')
    rows=[];checks=[]
    for level in levels:
        records=[]
        for label,x in geometries:
            e,g=evaluator(x,level);e=float(e);g=None if g is None else np.asarray(g,float)
            if not np.isfinite(e) or (g is not None and (g.shape!=np.shape(x) or not np.isfinite(g).all())):raise ValueError('Nonfinite evaluation')
            records.append(dict(label=label,E=e,gradient=None if g is None else g.tolist()))
        rows.append(dict(level=level,records=records))
        if len(rows)>1:
            a,b=rows[-2]['records'],records;ea=np.array([r['E'] for r in a]);eb=np.array([r['E'] for r in b]);d=(eb-ea)*K;gdiff=[float(np.max(abs(np.array(u['gradient'])-np.array(v['gradient'])))) for u,v in zip(a,b) if u['gradient'] is not None and v['gradient'] is not None];gd=max(gdiff) if len(gdiff)==len(a) else None
            checks.append(dict(levels=[rows[-2]['level'],level],absolute_energy_delta=float(max(abs(d))),relative_energy_delta=float(max(abs(d-d[0]))),gradient_delta=gd,pass_energy=bool(max(abs(d))<=energy_tol and max(abs(d-d[0]))<=energy_tol),pass_gradient=None if gd is None else gd<=grad_tol))
    # Two consecutive passing comparisons, not an error proof. Never certify absent derivatives.
    energy_pass=len(checks)>=2 and all(c['pass_energy'] for c in checks[-2:]);grad_pass=len(checks)>=2 and all(c['pass_gradient'] is True for c in checks[-2:]);return dict(rows=rows,checks=checks,energy_pass=energy_pass,gradient_pass=grad_pass,passed=energy_pass and (grad_pass or not require_gradient),certification='numerical mesh diagnostic only',require_gradient=require_gradient)
