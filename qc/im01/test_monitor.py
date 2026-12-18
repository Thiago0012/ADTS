"""A two-direction sample can miss an instability even on a quadratic PES."""
from pathlib import Path
import unittest,sys
import numpy as np
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'engine/R12'))
from irc_r314 import Settings,transverse_probe
from optts_r314 import Oracle

class Probe(unittest.TestCase):
    def test_hidden_direction(self):
        for k in [-.01,.01]:
            H=np.diag([1.,1.,1.,1.,1.,k])
            o=Oracle(lambda x:(.5*x@H@x,H@x),50)
            x=np.eye(6)[0]
            two=transverse_probe(o,x,x,Settings(monitor_modes=2))
            full=transverse_probe(o,x,x,Settings(monitor_modes=5))
            self.assertFalse(two['warning'])
            self.assertEqual(full['warning'],k<0)
            self.assertEqual(full['sampled'],5)
            self.assertAlmostEqual(full['ritz_min'],k,places=12)
if __name__=='__main__':unittest.main()
