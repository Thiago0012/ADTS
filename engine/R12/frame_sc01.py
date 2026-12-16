"""Symmetry-adapted coordinates for cubic quadratures. Coordinates are rows."""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class CubicFrame:
    group: tuple
    center: tuple
    min_span: float = .35  # bohr

    @classmethod
    def choose(cls, elements, x):
        # One chart per composition, never select by geometry or atom number.
        groups = {e: tuple(i for i, t in enumerate(elements) if t == e)
                  for e in sorted(set(elements))}
        for k in (4, 3, 2):
            options = [g for g in groups.values() if len(g) == k and (k > 2 or len(elements) > 2)]
            if options:
                # Prefer a heavy atom framework to the hydrogen shell.
                group = min(options, key=lambda g: (elements[g[0]] == 'H', elements[g[0]]))
                rest = tuple(i for i in range(len(elements)) if i not in group)
                frame = cls(group, rest if k == 2 else ())
                frame.evaluate(x)
                return frame
        raise ValueError('SC01 needs a class of 2, 3 or 4 equivalent elements and a nonlinear chart')

    def metadata(self):
        return dict(scheme='SC01-simplex-polar-Oh-v1', group=list(self.group),
                    center=list(self.center), min_span_bohr=self.min_span)

    def _basis(self, x):
        x = np.asarray(x, float)
        k = len(self.group)
        t = np.zeros((len(x), 3 if k == 4 else 2))
        idx = list(self.group)
        if k == 4:
            t[idx] = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/2
            right = np.eye(3)
        elif k == 3:
            h = np.array([[1.,1.],[-1.,1.],[0.,-2.]])/np.sqrt([2.,6.])
            t[idx] = h
            # Twist by a quarter turn so odd permutations also flip the normal.
            right = np.vstack((h[:,1], -h[:,0], np.ones(3)/np.sqrt(3)))
        else:
            t[idx,0] = np.array([1.,-1.])/np.sqrt(2)
            t[idx,1] = .5
            t[list(self.center),1] = -1./len(self.center)
            right = np.eye(3)
        z = x-x.mean(axis=0)
        l, s, vt = np.linalg.svd(z.T@t, full_matrices=False)
        if s[-1] < self.min_span:
            raise ValueError('SC01 rank-deficient or nearly linear chart; no axis switching')
        u = l@vt
        b = u if k == 4 else np.column_stack((u, np.cross(u[:,0],u[:,1])))
        return z, b@right, t, u, s, vt, right

    def evaluate(self, x):
        z, b, *_ = self._basis(x)
        return z@b, b

    def pullback(self, x, g):
        """Adjoint of thin polar decomposition, including the moving plane."""
        z, b, t, u, s, vt, right = self._basis(x)
        g = np.asarray(g, float)
        grad_b = (z.T@g)@right.T
        if u.shape[1] == 2:
            grad_u = grad_b[:,:2].copy()
            grad_u[:,0] += np.cross(u[:,1], grad_b[:,2])
            grad_u[:,1] += np.cross(grad_b[:,2], u[:,0])
        else:
            grad_u = grad_b
        # H Omega + Omega H = U.T dA - dA.T U, H = V diag(s) V.T
        m = u.T@grad_u
        omega = vt.T @ ((vt@(m-m.T)@vt.T)/(s[:,None]+s)) @ vt
        grad_a = u@omega + ((grad_u-u@m)@vt.T/s)@vt
        grad_z = g@b.T + t@grad_a.T
        return grad_z-grad_z.mean(axis=0)
