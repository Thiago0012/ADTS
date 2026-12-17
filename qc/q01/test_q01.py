"""Analytic guards for Q01. No molecular SCF."""
from pathlib import Path
import sys, unittest, copy
from dataclasses import replace
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'engine/R12'))
from hess_r314 import Oracle, empirical_hessian, reconstruct, spectrum
from freq_r314 import chart, analyze_cartesian, analyze_projected, spectrum_ok
from integrated_r314 import Session, execute

class Bond:
    pid='test-A'
    def eg(self,x):
        v=x[0]-x[1]
        d=np.linalg.norm(v)
        g=(d-2)*v/d
        return .5*(d-2)**2,np.array([g,-g])

x=np.array([[0.,0.,0.],[2.,0.,0.]])
class TestQ01(unittest.TestCase):
    def test_alias(self):
        k=4*np.pi/.003
        def eg(z):return .5*z@z+2*(np.cos(k*z[0])-1)/k**2,z-2*np.sin(k*z)/k
        self.assertIsNone(empirical_hessian(Oracle(eg),np.zeros(1))['index'])

    def test_wrong_energy(self):
        a=empirical_hessian(Oracle(lambda z:(0.,z)),np.zeros(3))
        self.assertEqual(a['reason'],'energy_gradient_disagreement')
        self.assertIsNone(a['index'])

    def test_hidden(self):
        # Positive Ritz subspace is identical for I and diag(1,1,-1)
        u=np.eye(3)[:,:2]
        model=reconstruct(np.eye(3),u,u,errors=np.zeros(2))
        self.assertIsNone(spectrum(model,0.,0.)['index'])
        A=np.diag([1.,1.,-1.])
        self.assertEqual(empirical_hessian(Oracle(lambda z:(z@A@z/2,A@z)),np.zeros(3))['index'],1)

    def test_cache(self):
        for attr in ('pid','m','policy','units'):
            s=Session(Bond(),[1.,1.])
            c=s.certify(x)
            self.assertTrue(spectrum_ok(c))
            c['frequencies_cm1']*=2
            self.assertFalse(spectrum_ok(c))
            before=s.calls
            self.assertTrue(spectrum_ok(s.certify(x)))
            self.assertEqual(s.calls,before)
            if attr=='pid':s.native.pid='test-B'
            elif attr=='policy':s.policy=replace(s.policy,h=.002)
            elif attr=='m':s.m=np.array([1.,2.])
            else:s.units=('Eh','angstrom','u')
            with self.assertRaises(RuntimeError):s.certify(x)

    def test_rank_and_mass(self):
        for dy,d in [(0.,4),(1.e-7,None),(.01,3)]:
            y=np.vstack([x,[1.,dy,0.]])
            c=chart(y,[1,12,1])
            if d is None:
                self.assertEqual(execute(Session(Bond(),[1.,12.,1.]),'freq',y)['status'],'GeometryDomainRejected')
            else:self.assertEqual(c.Q.shape[1],d)
        c=chart(x,[.25,.25])
        A=3.e-6*c.internal@c.internal.T
        r=analyze_cartesian(c,A,np.zeros_like(x),cartesian_error=3.e-6,evidence='empirical_complete')
        self.assertIsNone(r['index'])
        self.assertAlmostEqual(r['error_indicator'],12.e-6)
        a=analyze_cartesian(c,np.eye(6),np.zeros_like(x),rigid_tol=1e-7,evidence='empirical_complete',error=0)
        self.assertIsNone(a['index'])
        a=analyze_projected(c,[[1]],np.ones_like(x))
        self.assertIsNone(a['index'])
        self.assertIsNone(analyze_projected(c,[[1]],np.zeros_like(x))['index'])

if __name__=='__main__':unittest.main()
