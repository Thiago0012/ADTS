from pathlib import Path
import sys,unittest,json,tempfile
from types import SimpleNamespace
import numpy as np
root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'research/im01'),str(root/'engine/R12'),str(root/'research/q021')]
from syntax import translate
from workflow import restore,digest
from qualification import audit
from run_r314 import driver

class TestInput(unittest.TestCase):
    def parse(self,body):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'calculation.inp';p.write_text(body)
            return translate(p)
    def test_tasks(self):
        for keywords,t in [('OptTS','optts'),('Freq OptTS','optts'),('NumFreq','freq'),
                           ('FREQ IRC','connect'),('IRC','connect'),('IRC OptTS','full'),
                           ('optts-connect','full'),('OptTS NumFreq IRC','full')]:
            self.assertEqual(self.parse('! HF STO-3G '+keywords)[1],t)
    def test_invalid(self):
        a='! HF STO-3G OptTS IRC\n'
        for bad in ['%irc\n InitHess read\nend','%irc\n Direction forward\nend',
                    '%geom\n Recalc_Hess 0\nend','%geom\n NumHess false\nend',
                    '%geom\n Calc_Hess false\nend','%irc\n MaxIter -1\nend',
                    '%irc\n Direction both','%geom\n MaxIter 5\n%irc\n end',
                    '%irc\n MaxIter 2\n MaxIter 4\nend']:
            with self.assertRaises(ValueError):self.parse(a+bad)
        for bad in ('Freq NumFreq','OPTTS-CONNECT IRC','NEB-TS','IRC CONNECT'):
            with self.assertRaises(ValueError):self.parse('! HF STO-3G '+bad)
    def test_native(self):
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'n.inp'
            for inp in (root/'qc/im01/inputs').glob('*.inp'):
                text,t,cfg,seq=translate(inp)
                f.write_text(text);d=driver.parse(f)
                self.assertEqual(len(d['geometry']),3 if inp.stem=='HCN' else 4,inp.name)
                if inp.stem=='integrated':
                    self.assertEqual((d['task'],d['geom_maxiter'],cfg['recalc_hess'],cfg['irc_steps']),('optts-connect',80,2,600))
                if inp.stem=='two_seeds':self.assertEqual(len(seq),1)
            for option in ('NORI','DEFGRID3','NEB-TS','TightOpt','VeryTightSCF','WB97X-D3'):
                f.write_text(text.replace('! HF','! HF '+option))
                with self.assertRaises(ValueError):driver.parse(f)
    def test_restart(self):
        obj=SimpleNamespace(native=SimpleNamespace(els=['N','H'],key=lambda y:'key'),m=np.array([14.,1.]),pid='test')
        a=dict(schema='ADTS-IM01/1',protocol='test',elements=['N','H'],masses=[14.,1.],x=[[0.,0.,0.],[1.,0.,0.]],units='bohr',key='key')
        b=dict(data=a,sha256=digest(a))
        self.assertEqual(restore(obj,b).shape,(2,3))
        a['x'][0][0]=2.
        with self.assertRaises(ValueError):restore(obj,b)
        for key,value in [('protocol','other'),('elements',['H','N']),('masses',[14.,2.]),('units','angstrom'),('key','new')]:
            data=dict(a,**{key:value})
            with self.assertRaises(ValueError):restore(obj,dict(data=data,sha256=digest(data)))
    def test_reject_incomplete(self):
        self.assertFalse(audit(SimpleNamespace(policy=None),dict(status='empirical_irc_agreement',branches=[]))['supported'])
if __name__=='__main__':unittest.main()
