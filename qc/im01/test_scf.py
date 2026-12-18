"""Gate the isolated precision extension without recomputing electronic data."""
from pathlib import Path
import unittest,sys
from inspect import signature
import os
p=Path(os.environ.get('IM01_ROOT',Path(__file__).resolve().parents[2]))
sys.path.insert(0,str(p/'engine/R12'))
import bootstrap_r12
from engine_r28 import scf
class Precision(unittest.TestCase):
    def test_default(self):
        self.assertEqual(signature(scf).parameters['scf_residual_tol'].default,1.e-8)
    def test_no_looser_threshold(self):
        for x in [1.e-5,0,-1.,float('nan'),float('inf')]:
            with self.assertRaisesRegex(ValueError,'residual threshold'):
                scf([],[],scf_residual_tol=x)
if __name__=='__main__':unittest.main()
