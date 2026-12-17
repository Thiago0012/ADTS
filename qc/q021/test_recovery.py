"""Fast standalone regression tests. No SCF or external archives required."""
import unittest,sys
from pathlib import Path
import numpy as np
from numpy.linalg import norm
root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'engine/R12'),str(root/'research/q021')]
from optts_metric_r314 import tr,schur,profile,search,unit,follow,metric
from molecular import transport,recover
from internal_chart import Internal
from freq_r314 import chart
from integrated_r314 import Session,Policy

class Recovery(unittest.TestCase):
    def setUp(self):
        self.m=np.array([16.,1.,1.]);self.e=['O','H','H']
        self.x=np.array([[0.,0.,0.],[1.45,1.11,0.],[-1.45,1.11,0.]])
        self.Q=chart(self.x,self.m).Q

    def test_tr(self):
        B=np.diag([-2.,1.,0.]);g=np.array([1.,-1.,4.])
        W=np.diag([1.,2.,.1]);C=np.diag([1.,.7,2.])
        t,d=tr(B,g,W,2.,C)
        np.testing.assert_allclose(t,[.5,1.,0.],atol=1e-13)
        self.assertEqual(d['rank'],2)
        t,d=tr(B,g,W,.05,C)
        self.assertAlmostEqual(t@W@t,.05**2,14)
        self.assertLess(norm(B.T@C@(B@t+g)+d['mu']*W@t),1e-10)
        with self.assertRaises(np.linalg.LinAlgError):tr(B,g,-W,.05)
        self.assertNotEqual(search(lambda x:(0.,np.ones(3)),[0.,0.,0.],B)['status'],'candidate')

    def test_chart(self):
        c=Internal(self.x,self.Q,self.e)
        t=np.array([.042,-.031,.078]);q,A,d=c.invert(t)
        self.assertLess(norm(c.evaluate(q)[0]-t),1e-12)
        B=np.diag([-1.,.1,1.]);g=np.array([-.01,.2,.001])
        def grad(z):
            e,J,_=c.evaluate(z)
            return J.T@(g+B@e)
        H=A.T@B@A+c.connection(q,g+B@t)
        for h in [1e-4,5e-5]:
            b=np.column_stack([(grad(q+r)-grad(q-r))/(2*h) for r in np.eye(3)*h])
            self.assertLess(norm(H-b),1e-7)
        with self.assertRaises(ValueError):c.invert(20*t)
        with self.assertRaises(ValueError):transport(B,self.Q,self.Q*0,self.m)
        np.testing.assert_allclose(transport(B,self.Q,self.Q,self.m)[0],B,atol=1e-12)

    def test_chemistry_does_not_override_spectrum(self):
        w=np.diag([-1.,-1.+1.e-7,.25])
        v,d=follow(w,np.ones(3),[0.,0.,1.])
        self.assertEqual(d['block'],2)
        self.assertAlmostEqual(v[2],0.)
        with self.assertRaises(ValueError):schur(w,np.ones(3),v)
        z,_,_=profile(lambda x:(x[0],np.array([1.,0.])),np.zeros(2),np.diag([-1.,1.]),np.array([1.,0.]))
        self.assertIsNone(z)

    def test_native_bridge_on_analytic_control(self):
        # Squared nonlinear internals. The analytic saddle has index one.
        phi=Internal(self.x,self.Q,self.e);B=np.diag([-.5,.5,.7])
        class Model:
            pid='unit-test-only'
            def eg(_,z):
                u,J,_,_=phi.graph.rows(z,np.eye(z.size))
                t=phi.L@(u-phi.z)
                return .5*t@B@t,(J.T@phi.L.T@B@t).reshape(z.shape)
        s=Session(Model(),self.m,Policy(min_pair_bohr=.35),100)
        with self.assertRaises(ValueError):recover(s,self.x,self.e,B,'AB',reserve=1)
        z=self.x+(self.Q@np.array([.02,.01,-.01])).reshape(self.x.shape)
        r=recover(s,z,self.e,B,'AB',reserve=45)
        self.assertTrue(r['success'])
        s.verify(r['x'],r['certificate'])
        with self.assertRaises(ValueError):s.verify(z,r['certificate'])
        with self.assertRaises(ValueError):s.verify(r['x'],dict(r['certificate'],E=1.))
        s.native.pid='other'
        with self.assertRaises(RuntimeError):s.eg(z)

if __name__=='__main__':unittest.main()
