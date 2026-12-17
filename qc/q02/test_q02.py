from campaign import *
import copy, unittest
from integrated_r314 import Session,Network,execute
from irc_r314 import connect
from optts_r314 import Oracle
from freq_r314 import spectrum_ok
class Pair:
    pid='immutable'
    root_id='root1'
    def eg(self,x):
        v=x[0]-x[1]
        r=np.linalg.norm(v)
        d=r-2
        g=4*d*(d*d-.25)*v/r
        return (d*d-.25)**2,np.array([g,-g])
x=np.array([[0.,0.,0.],[2.,0.,0.]])
class Test(unittest.TestCase):
    def test_guard(self):
        s=Session(Pair(),[1.,2.])
        c=s.certify(x)
        self.assertTrue(spectrum_ok(c))
        for k,v in [('protocol','wrong'),('E',100.),('unstable_mode',np.ones_like(x)),('masses_u',[2.,1.]),('geometry_bohr',x+.2),('frequencies_cm1',[999.])]:
            bad=dict(c,**{k:v})
            with self.assertRaises(ValueError):Network(s).register([],x,bad)
        with self.assertRaises(ValueError):s.verify(x+.2,c)
        s.native.root_id='root2'
        with self.assertRaises(RuntimeError):s.certify(x)
    def test_no_injection(self):
        with self.assertRaises(ValueError):connect(None,x,certificate={'kind':'index1'})
        s=Session(Pair(),[1.,2.])
        self.assertNotEqual(execute(s,'connect',x*.75)['status'],'empirical_irc_agreement')
        self.assertNotEqual(execute(s,'connect',x*.95)['status'],'empirical_irc_agreement')
        self.assertNotEqual(execute(Session(Pair(),[1.,2.],budget=3),'connect',x)['status'],'empirical_irc_agreement')
    def test_foreign_adapter(self):
        from irc_r314 import connect_molecular
        class Foreign(Pair):
            calls=0
            def classify(self,*args):raise AssertionError('foreign callback invoked')
        with self.assertRaises(ValueError):connect_molecular(Foreign(),x,[1.,2.])
        with self.assertRaises(ValueError):connect_molecular(Pair(),x,[1.,2.],launch_v=np.ones(2))
    def test_completion(self):
        from optts_r314 import ProbeTable
        from hess_r314 import hvp
        rng=np.random.default_rng(721)
        Q=np.linalg.qr(rng.normal(size=(21,21)))[0]
        H=(Q@np.diag(np.linspace(-.001,.7,21)))@Q.T
        o=Oracle(lambda z:(.5*z@H@z,H@z))
        z=np.zeros(21)
        t=ProbeTable(o,z,.003)
        for u in np.eye(21)[:8]:hvp(t.eg,z,u,.003)
        self.assertIsNone(t.complete(24))
        B,d=t.complete(26)
        self.assertTrue(d['usable'] and o.calls==42)
        np.testing.assert_allclose(B,H,atol=1e-13)
        t.rows[0]=t.rows[2]
        self.assertIsNone(t.complete(26))
    def test_reuse(self):
        s=Session(Pair(),[1.,2.])
        s.certify(x)
        c=s.certify(x)
        self.assertEqual(c['new_Eg'],0)
        s.certificates[x.tobytes()]['index']=0
        with self.assertRaises(ValueError):s.certify(x)
if __name__=='__main__':unittest.main()
