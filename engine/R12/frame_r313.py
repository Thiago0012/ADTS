"""R31.3 candidate: fixed labelled, differentiable molecular frame (bohr).
For nonlinear geometries only. Anchor indices chosen once from initial geometry.
No switching, torque projection, electronic or solvation approximations.
"""
import numpy as np
from dataclasses import dataclass


def _xyz(x):
    x = np.asarray(x, dtype=float)
    if x.ndim != 2 or x.shape[1] != 3 or not np.isfinite(x).all():
        raise ValueError('R313: invalid Cartesian geometry')
    return x

@dataclass(frozen=True)
class MolecularFrame:
    anchors: tuple
    min_length: float = 0.35
    min_sine: float = 0.08

    @classmethod
    def choose(cls, x):
        x = _xyz(x)
        if len(x) < 3:
            raise ValueError('R313 molecular frame requires at least three noncollinear atoms')
        # Choose a well-conditioned triangle; invariant under rigid motions.
        # Lexicographic tie break within tolerance avoids orientation-dependent
        # switches caused by rounding at a symmetric initial geometry.
        candidates = []
        for a in range(len(x)):
            for b in range(len(x)):
                if b == a: continue
                u = x[b] - x[a]; l = np.linalg.norm(u)
                if l < cls.min_length: continue
                for c in range(len(x)):
                    if c in (a,b): continue
                    v = x[c] - x[a]; m = np.linalg.norm(v)
                    if m < cls.min_length: continue
                    area = np.linalg.norm(np.cross(u,v)); sine = area/(l*m)
                    if sine < cls.min_sine: continue
                    # Smaller derivative amplification for long, perpendicular vectors.
                    score = min(l,m)*sine
                    candidates.append((score,(a,b,c)))
        if not candidates:
            raise ValueError('R313: no nondegenerate molecular frame')
        best = max(s for s,_ in candidates)
        ids = min(ids for s,ids in candidates if best-s <= 1e-10*max(1.,best))
        return cls(ids)

    def _parts(self,x):
        x = _xyz(x); a,b,c = self.anchors
        u=x[b]-x[a]; v=x[c]-x[a]
        l=np.linalg.norm(u); m=np.linalg.norm(v)
        if min(l,m)<self.min_length: raise ValueError('R313: frozen frame anchor too short')
        e=u/l; t=float(v@e); w=v-t*e; n=np.linalg.norm(w)
        if n/m<self.min_sine: raise ValueError('R313: frozen frame near collinearity; no re-anchoring within job')
        h=w/n; k=np.cross(e,h)
        return x-x.mean(axis=0),u,v,l,e,t,n,h,k

    def evaluate(self,x):
        z,u,v,l,e,t,n,h,k=self._parts(x)
        B=np.column_stack((e,h,k))
        return z@B,B

    def jvp(self,x,dx):
        z,u,v,l,e,t,n,h,k=self._parts(x); dx=_xyz(dx)
        if dx.shape!=z.shape: raise ValueError('R313: direction shape mismatch')
        a,b,c=self.anchors; du=dx[b]-dx[a]; dv=dx[c]-dx[a]
        de=(du-e*(e@du))/l; dt=dv@e+v@de
        dw=dv-dt*e-t*de; dh=(dw-h*(h@dw))/n
        dk=np.cross(de,h)+np.cross(e,dh)
        B=np.column_stack((e,h,k)); dB=np.column_stack((de,dh,dk))
        return (dx-dx.mean(axis=0))@B+z@dB

    def pullback(self,x,g):
        """Analytic reverse-mode J^T g, O(N); no dense Jacobian in production."""
        z,u,v,l,e,t,n,h,k=self._parts(x); g=_xyz(g)
        if g.shape!=z.shape: raise ValueError('R313: gradient shape mismatch')
        B=np.column_stack((e,h,k)); gx=g@B.T; gx-=gx.mean(axis=0)
        be,bh,bk=(z.T@g).T
        be=be+np.cross(h,bk); bh=bh+np.cross(bk,e)
        bw=(bh-h*(h@bh))/n
        bv=bw-e*(e@bw)
        be=be-t*bw-v*(e@bw)
        bu=(be-e*(e@be))/l
        a,b,c=self.anchors; gx[b]+=bu; gx[c]+=bv; gx[a]-=bu+bv
        return gx

    def metadata(self):
        return {'scheme':'r313-labelled-triad-v1','anchors_zero_based':list(self.anchors),
                'min_length_bohr':self.min_length,'min_sine':self.min_sine,
                'scope':'nonlinear fixed atom order; permutation invariance not established'}


def transport_gradient(frame,x,out,g):
    """Return gradient and component ledger in original Cartesian coordinates."""
    out=dict(out); g=np.asarray(g,float)
    parts={k:frame.pullback(x,v).tolist() for k,v in out['gradient_components'].items()}
    raw=out.get('solvent_gradient_components')
    if raw is not None:
        out['solvent_gradient_components']={k:frame.pullback(x,v).tolist() for k,v in raw.items()}
    lab=frame.pullback(x,g)
    if not np.allclose(sum(np.asarray(v) for v in parts.values()),lab,rtol=0,atol=1e-10):
        raise RuntimeError('R313: transported gradient ledger fails closure')
    out['gradient_components']=parts; out['gradient_norm']=float(np.linalg.norm(lab))
    d=dict(out['gradient_diagnostics']); out['canonical_gradient_diagnostics']=d.copy()
    net=lab.sum(axis=0); torque=np.cross(x-x.mean(axis=0),lab).sum(axis=0)
    d.update(component_norms_Eh_per_bohr={k:float(np.linalg.norm(v)) for k,v in parts.items()},
             net_gradient_Eh_per_bohr=net.tolist(),net_gradient_norm_Eh_per_bohr=float(np.linalg.norm(net)),
             net_torque_Eh=torque.tolist())
    out['gradient_diagnostics']=d;out['gradient_kind']+=' + r313_full_frame_chain_rule'
    out['molecular_frame']=frame.metadata();return out,lab
