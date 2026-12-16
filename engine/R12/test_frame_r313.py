"""Independent deterministic frame/chain-rule tests; NOT electronic qualification."""
import json
import numpy as np
from scipy.spatial.transform import Rotation
from frame_r313 import MolecularFrame,transport_gradient


def run():
    rng=np.random.default_rng(313); maxima={k:0. for k in ['coordinates_bohr','jvp_fd','adjoint_identity','energy_fd_Eh_per_bohr','rotated_gradient_Eh_per_bohr','net_force_Eh_per_bohr','torque_Eh','hessian_directional','ledger_closure']}
    # Deliberately anisotropic smooth scalar in canonical coordinates. This
    # exposes errors hidden by testing a rotationally invariant scalar alone.
    count=0
    def update(k,v):maxima[k]=max(maxima[k],float(np.max(np.abs(v))))
    for n in (3,4,5,9,17):
        for case in range(8):
            x=rng.normal(size=(n,3))*2; frame=MolecularFrame.choose(x); y,B=frame.evaluate(x)
            q=Rotation.random(random_state=rng).as_matrix(); xr=x@q.T+rng.normal(size=3)
            assert MolecularFrame.choose(xr).anchors==frame.anchors
            update('coordinates_bohr',frame.evaluate(xr)[0]-y)
            d=rng.normal(size=x.shape);d/=np.linalg.norm(d);w=rng.normal(size=x.shape)
            h=1e-5;dy=frame.jvp(x,d);g=frame.pullback(x,w)
            update('jvp_fd',(frame.evaluate(x+h*d)[0]-frame.evaluate(x-h*d)[0])/(2*h)-dy)
            update('adjoint_identity',np.sum(d*g)-np.sum(w*dy))
            weights=rng.uniform(.1,.7,size=x.shape); lin=rng.uniform(-.3,.3,size=x.shape)
            def val(z):
                yy,_=frame.evaluate(z);return float(np.sum(.5*weights*yy**2+lin*np.sin(yy)))
            def grad(z):
                yy,_=frame.evaluate(z);return frame.pullback(z,weights*yy+lin*np.cos(yy))
            gy=weights*y+lin*np.cos(y); gx=grad(x)
            update('energy_fd_Eh_per_bohr',(val(x+h*d)-val(x-h*d))/(2*h)-np.sum(gx*d))
            update('rotated_gradient_Eh_per_bohr',grad(xr)-gx@q.T)
            update('net_force_Eh_per_bohr',gx.sum(0));update('torque_Eh',np.cross(x-x.mean(0),gx).sum(0))
            # Hessian symmetry via two independent directional derivatives of gradient.
            v=rng.normal(size=x.shape);v/=np.linalg.norm(v)
            hd=(grad(x+h*d)-grad(x-h*d))/(2*h);hv=(grad(x+h*v)-grad(x-h*v))/(2*h)
            update('hessian_directional',np.sum(v*hd)-np.sum(d*hv))
            out={'gradient_components':{'a':(.4*gy).tolist(),'b':(.6*gy).tolist()},'gradient_diagnostics':{},'gradient_kind':'toy'}
            out,gg=transport_gradient(frame,x,out,gy)
            update('ledger_closure',np.sum(list(out['gradient_components'].values()),axis=0)-gg)
            count+=1
    # Symmetric tetrahedron + real initial Si(OH)4-like geometry, tie handling.
    tet=np.array([[0,0,0],[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],float)
    f=MolecularFrame.choose(tet)
    for _ in range(20):
        q=Rotation.random(random_state=rng).as_matrix();assert MolecularFrame.choose(tet@q.T+1.).anchors==f.anchors
    for x in (np.zeros((1,3)),np.array([[0,0,0],[1,0,0]]),np.array([[0,0,0],[1,0,0],[2,0,0]])):
        try:MolecularFrame.choose(x)
        except ValueError:pass
        else:raise AssertionError('degenerate accepted')
    # No dynamic re-anchoring, even if other atoms could supply an alternative.
    bad=tet.copy();a,b,c=f.anchors;bad[c]=bad[a]+2*(bad[b]-bad[a])
    try:f.evaluate(bad)
    except ValueError:pass
    else:raise AssertionError('degenerate frozen frame accepted')
    thresholds={'coordinates_bohr':1e-11,'jvp_fd':1e-7,'adjoint_identity':1e-10,'energy_fd_Eh_per_bohr':1e-6,'rotated_gradient_Eh_per_bohr':1e-10,'net_force_Eh_per_bohr':1e-10,'torque_Eh':1e-10,'hessian_directional':1e-6,'ledger_closure':1e-10}
    for k,v in maxima.items():assert v<=thresholds[k],(k,v,thresholds[k])
    return dict(scope='geometry and artificial differentiable scalar only; no SCF/ADTS-SOLV energies or OPTTS',random_configurations=count,symmetric_rotation_cases=20,degenerate_cases_rejected=4,maxima=maxima,thresholds=thresholds,status='PASS')

if __name__=='__main__':print(json.dumps(run(),indent=2))
