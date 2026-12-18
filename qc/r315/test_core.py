from points import *
from core_r315 import orthogonalize
import unittest
from reference.core import orthogonalizer

class Metric(unittest.TestCase):
    def test_perm(self):
        rng=np.random.default_rng(315)
        Q=np.linalg.qr(rng.normal(size=(24,24)))[0]
        S=(Q@np.diag(np.repeat([.0001,.1,1.,2.],6)))@Q.T
        idx=np.ix_(*(2*[rng.permutation(len(S))]))
        X,_=orthogonalizer(S)
        for dr in ('evd','evr','ev'):
            s,A,d=orthogonalize(S[idx],dr)
            self.assertLess(norm(A-X[idx],2),1e-8)
            self.assertLess(d['metric_2'],1e-10)
            self.assertEqual(d['rank'],24)
    def test_refuse(self):
        for a in (np.diag([1,1e-12]),np.diag([-1,1]),[[1,.1],[.2,1]],[[np.nan]],[],np.diag([200,1.e-8])):
            with self.assertRaises(ValueError):orthogonalize(a,'evd')
        with self.assertRaises(ValueError):orthogonalize(np.eye(2),'auto')
    def test_rank_crossing(self):
        for dr in ['ev','evd','evr']:
            orthogonalize(np.diag([1.,1.01e-8]),dr)
            with self.assertRaises(ValueError) as r:orthogonalize(np.diag([1.,.99e-8]),dr)
            self.assertEqual(r.exception.args[1]['rank'],1)

if __name__=='__main__':unittest.main()
