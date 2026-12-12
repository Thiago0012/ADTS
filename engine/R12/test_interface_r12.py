import bootstrap_r12
from pathlib import Path
import numpy as np,json,sys,tempfile,shutil
from run_r12 import main
from input_r12 import parse
from report_r12 import Report
from molecular_r12 import network
from threadpoolctl import threadpool_limits
root=Path(__file__).resolve().parent;result={};dest=root/'validated_examples';dest.mkdir(exist_ok=True)
def run(path,*args):
    sys.argv=['adts',str(path),*args];return main()
with tempfile.TemporaryDirectory() as td:
    work=Path(td);f=work/'H2.inp';f.write_text((root/'examples/H2/H2.inp').read_text());assert run(f)==0
    r=json.loads((work/'H2.json').read_text());assert r['status']=='gradient_computed' and r['gradient_checkpoints']==1;assert (work/'H2.grad').exists() and not (work/'H2.last_scf.xyz').exists();assert 'ADTS TERMINATED NORMALLY' in (work/'H2.out').read_text();result['native_engrad']=r
    assert run(f,'--resume')==0;r=json.loads((work/'H2.json').read_text());assert r['new_evaluations']==0 and r['reused']==1;result['native_resume']=r
    assert run(f)==2;f.write_text(f.read_text().replace('0.74','0.75'));assert run(f,'--resume')==2;result['overwrite_and_changed_input']='rejected'
    for p in work.glob('H2.*'):
        if p.is_file():shutil.copyfile(p,dest/p.name)
    (dest/'H2.inp').write_text((root/'examples/H2/H2.inp').read_text()) # original successful input
    # Real minimum and frequency through native driver, HF gas, no external engine.
    f=work/'H2_opt.inp';f.write_text('! HF STO-3G OPT\n%resources\n memory_mib 700\n threads 2\n budget 100\nend\n* xyz 0 1\nH 0 0 0\nH 0 0 0.78\n*\n');assert run(f)==0;r=json.loads((work/'H2_opt.json').read_text());assert r['classification']['kind']=='minimum' if 'classification' in r else r['optimization']['classification']['kind']=='minimum';assert (work/'H2_opt.hess').exists() and (work/'H2_opt.freq').exists();result['native_opt']=dict(status=r['status'],E=r['E'],calls=r['new_evaluations'],classification=r['optimization']['classification']);
    for p in work.glob('H2_opt.*'):
        if p.is_file():shutil.copyfile(p,dest/p.name)
    (root/'interface_tests.json').write_text(json.dumps(result,indent=2));print('PASS native interface',flush=True)
