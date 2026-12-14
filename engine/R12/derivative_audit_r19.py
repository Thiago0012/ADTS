"""Directional E/g/Hv checks. No state classification or adaptive accuracy change.
The caller must supply evaluations at an identical physical/numerical protocol.
Coordinates in bohr; direction is normalized in Cartesian coordinates.
"""
import numpy as np

def directional_check(eg,x,v,step=1e-3):
    x=np.asarray(x,float);v=np.asarray(v,float).reshape(x.shape);n=np.linalg.norm(v)
    if not np.isfinite(step) or step<=0 or not np.isfinite(n) or n==0:raise ValueError('Positive step and nonzero direction required')
    v=v/n;E,g=eg(x);g=np.asarray(g,float);rows=[];prev=None
    for h in (step,step/2):
        ep,gp=eg(x+h*v);em,gm=eg(x-h*v);hv=(np.asarray(gp)-np.asarray(gm))/(2*h);fd=(ep-em)/(2*h);curv=float(np.sum(v*hv));curv_e=(ep-2*E+em)/(h*h)
        row=dict(step_bohr=h,gradient_directional_error_Eh_per_bohr=float(abs(fd-np.sum(g*v))),curvature_Eh_per_bohr2=curv,curvature_energy_difference_Eh_per_bohr2=float(abs(curv-curv_e)),hv=hv.tolist(),hv_step_discrepancy_Eh_per_bohr2=None if prev is None else float(np.linalg.norm(hv-prev)))
        rows.append(row);prev=hv
    return rows
