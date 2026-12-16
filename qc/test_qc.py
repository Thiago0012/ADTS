import unittest, copy, math, tempfile, json
from pathlib import Path
import run
class TestQC(unittest.TestCase):
    def setUp(self):
        self.c={'status':'index1_nuclear','energy':-2.,'energy_tol':1e-7,'frequencies':[-100.,200.],'freq_tol':.1,'max_gradient':1e-5}
        self.d={'status':'index1_nuclear','exit_code':0,'E':-2.,'classification':{'stationary':True,'index':1,'near_zero':0,'certification':'independent_numerical_hessian','hessian_audits':[{},{}],'gradient_norm':1e-7,'vibrational_dimension':2,'frequencies_cm1':[-100.,200.]}}
    def check(self,c=None,d=None,code=0,timed=False):return run.assert_case(c or self.c,d or self.d,code,timed)[0]
    def test_valid(self):self.assertFalse(self.check())
    def test_timeout(self):self.assertTrue(self.check(timed=True))
    def test_exit(self):self.assertTrue(self.check(code=2))
    def test_summary_exit(self):self.d['exit_code']=2;self.assertTrue(self.check())
    def test_false_saddle(self):self.d['classification']['index']=2;self.assertTrue(self.check())
    def test_gradient(self):self.d['classification']['gradient_norm']=2e-5;self.assertTrue(self.check())
    def test_hessian(self):self.d['classification']['hessian_audits']=[{}];self.assertTrue(self.check())
    def test_spectrum(self):self.d['classification']['frequencies_cm1']=[-100.,-200.];self.assertTrue(self.check())
    def test_energy(self):self.d['E']=-1.9;self.assertTrue(self.check())
    def test_nonfinite(self):self.d['E']=float('nan');self.assertTrue(self.check())
    def test_expected_failure(self):self.assertFalse(self.check({'status':'incomplete','exit':2,'max_evaluations':1},{'status':'incomplete','exit_code':2,'new_evaluations':1},2))
    def test_budget_violation(self):self.assertTrue(self.check({'status':'incomplete','exit':2,'max_evaluations':1},{'status':'incomplete','exit_code':2,'new_evaluations':2},2))
    def test_missing_gradient(self):self.assertTrue(self.check({'status':'gradient_computed'},{'status':'gradient_computed','exit_code':0,'E':-2.,'elements':['H']},0))
    def test_catalog(self):self.assertEqual(len(run.verify()['cases']),20)
    def test_rotation(self):
        import numpy as np
        x=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1.]])
        g=x-0.25;R=np.array([[0,-1,0],[1,0,0],[0,0,1.]])
        a=dict(elements=['H']*4,geometry_bohr=x.tolist(),gradient=g.tolist());b=dict(elements=['H']*4,geometry_bohr=(x@R+2).tolist(),gradient=(g@R).tolist());self.assertLess(run.rotation(a,b),1e-12)
        b['gradient'][0][0]+=.01;self.assertGreater(run.rotation(a,b),.009)
if __name__=='__main__':unittest.main(verbosity=2)
