"""Paired curvature estimates on a fixed Q01 chart, for noisy third derivatives."""
import numpy as np
from numpy.linalg import norm

def select_curvature(launch,cfg,factors=(1,)):
    history=[]
    for scale in factors:
        h=cfg.launch_fd*scale
        if not 0<h<=.024:raise ValueError('launch FD out of range')
        a,da=launch(h);b,db=launch(h/np.sqrt(2.))
        diff=norm(a-b)
        ok=diff<=max(.01*norm(b),1.e-5) and .5*cfg.kick*norm(b)<=.25
        history.append(dict(scale=scale,first=da,second=db,used=bool(ok),difference=diff))
        if ok:return b,history
    return None,history
