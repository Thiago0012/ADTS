"""Distinguish angular energy anisotropy from a nonconservative gradient."""
from qualify import *
from scipy.spatial.transform import Rotation

def turn(r,ev,x,ch):
    e,g=ev(x)
    z=x-np.average(x,axis=0,weights=ch.masses)
    torque=np.cross(z,g.reshape(x.shape)).sum(axis=0)
    axis=torque/norm(torque)
    r.update(torque=torque,axis=axis,angular=[])
    for h in (.002,.0005):
        a,b=[ev(x-z+z@Rotation.from_rotvec(t*axis).as_matrix().T)[0] for t in (h,-h)]
        r['angular'].append(dict(step_rad=h,energy_slope=(a-b)/(2*h),gradient_slope=axis@torque))

if __name__=='__main__':
    for n in ('DFT','XT'):
        examine('angular'+n,(raw/'map'/n/'run.inp').read_text().replace('FREQ','ENGRAD'),turn)
    s=(raw/'Q01/WT/run.inp').read_text()
    x=np.array(load(raw/'Q01/WT/run.adts/run.summary.json')['geometry_bohr'])
    job('map/WT',coords(s,x[P[4]]@rot.T+[1.,2.,3.]).replace('budget 110','budget 55'))
