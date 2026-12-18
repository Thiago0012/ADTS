import sys,unittest
from pathlib import Path
import numpy as np
from numpy.linalg import norm
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'research/im01'))
from stiff import ward,bordered

class StiffTests(unittest.TestCase):
    def test_border(self):
        H=np.diag([.0001,.3,.6]);r=np.array([1.,0.,0.]);g0=-np.array([1.0e-5,0.,0.])
        w=np.array([.011,.001,.0003]);L=.01
        for _ in range(8):
            g=g0+H@w
            w-=bordered(H,w,g,L)
        self.assertLess(norm(w-r*L),1.e-13)
        self.assertLess(norm(w+L*(g0+H@w)/norm(g0+H@w)),1.e-13)
        with self.assertRaises(ValueError):bordered(H,np.zeros(3),g0,L)
    def test_ward(self):
        rng=np.random.default_rng(173)
        x=rng.normal(size=(6,3));m=np.array([12.,16.,1.,14.,1.,28.]);s=np.sqrt(m)
        R=x[:,None,:]-x[None,:,:]
        g=np.sum(R*np.sum(R**2,axis=2)[:,:,None],axis=1)/s[:,None]
        B=rng.normal(size=(18,18));B=(B+B.T)/2
        H=ward(B,x,m,g.ravel())
        self.assertLess(norm(H-H.T),1e-13)
        for v in np.eye(3):
            self.assertLess(norm(H@(v*s[:,None]).ravel()),1e-11)
            self.assertLess(norm(H@(np.cross(v,x)*s[:,None]).ravel()-np.cross(v,g).ravel()),1e-10)
        self.assertLess(norm(H-ward(H,x,m,g.ravel())),1e-10)
if __name__=='__main__':unittest.main()
