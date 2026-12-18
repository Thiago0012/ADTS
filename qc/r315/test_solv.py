"""No SCF needed. Exercise profile refusals, symmetry, SPD and actual CLI replay."""
from solv_native import *
from solv_math import regular,sym
from atlas_sc02 import atlas
from response_sc02 import Response
import unittest,subprocess,tempfile

class Checks(unittest.TestCase):
    def test_zero(self):
        for row in regular():
            self.assertGreaterEqual(row['lambda_min'],.25-1e-13)
            self.assertLess(row['raw_difference'],1e-12)
            self.assertLess(abs(row['dg']),1e-8)
            self.assertLess(abs(row['dH']),1e-6)
    def test_reject(self):
        for bad in ([-1.,.5],[np.nan,1.],[1.,1.1]):
            with self.assertRaises(ValueError):Response(np.eye(2),bad,[1.,1.])
        with self.assertRaises(ValueError):Response(np.eye(2),[0.,1.],[0.,1.])
        for case in ('HCN','AlOH'):
            e,x,_=read(case)
            with self.assertRaises(ValueError):atlas(e,x)
        e,x,_=read('SiOH4_590')
        with self.assertRaises(MemoryError):
            plan(e,x,basis(tuple(e),'sto-3g'),974,native.driver.JobResources(1500,work,128))
    def test_sym(self):
        self.assertTrue(sym('SiH2O')['passed'])
    def test_cli(self):
        inp=here/'inputs/Water_SC02.inp'
        with tempfile.TemporaryDirectory(dir=work) as d:
            tmp=Path(d)
            def run(n,path,*args):
                a=subprocess.run([str(root/'adts-r315'),str(path),'--out',str(tmp/n),*args],
                                 capture_output=True,text=True)
                return a.returncode,a.stdout+a.stderr
            for idx,(a,b,why) in enumerate([('HF','PBE','requires HF'),('TightSCF','','requires HF'),
                 ('ADTS-SOLV(Water-GC2)','','requires ADTS-SOLV'),('ENGRAD','ENGRAD IRC','standalone'),
                 ('1e-10','1e-8','requires HF')]):
                p=tmp/'bad.inp';p.write_text(inp.read_text().replace(a,b))
                rc,msg=run(str(idx),p,'--sc02','--plan')
                self.assertNotEqual(rc,0)
                self.assertIn(why,msg)
            for task in ['ENGRAD','Freq','OptTS Freq','OptTS IRC','IRC']:
                p=tmp/'good.inp';p.write_text(inp.read_text().replace('ENGRAD',task))
                rc,msg=run(task,p,'--sc02','--plan')
                self.assertEqual(rc,0,msg)
            p=tmp/'duplicate.inp'
            p.write_text(inp.read_text().replace('GridLebedev','GridLebedev ADTS-SOLV(Water-SC02)'))
            rc,msg=run('conflict',p,'--plan')
            self.assertNotEqual(rc,0)
            self.assertIn('second solvent',msg)
            src=work/'solv_tests/cli'
            if (src/'result.json').exists():
                rc,msg=run('same',inp,'--sc02','--resume-from',str(src),'--replay-only')
                self.assertEqual(rc,0,msg)
                self.assertIn('0 new E/g, 1 imported',msg)
                self.assertIn('SC02-G-v1-350',(tmp/'same/water.json').read_text())
                rc,msg=run('embedded',here/'inputs/Water_SC02_embedded.inp','--resume-from',str(src),'--replay-only')
                self.assertEqual(rc,0,msg)
                self.assertIn('0 new E/g, 1 imported',msg)
                for tag,k in [('different',590),('legacy',350)]:
                    p=tmp/'other.inp';p.write_text(inp.read_text().replace('350',str(k)))
                    flags=['--sc02'] if tag=='different' else []
                    rc,msg=run(tag,p,*flags,'--resume-from',str(src),'--replay-only')
                    self.assertNotEqual(rc,0)
                    self.assertIn('checkpoint protocol mismatch',msg)
if __name__=='__main__':unittest.main()
