"""Only resume a partial CLI job after copying the immutable native checkpoints."""
import sys,os,json
from pathlib import Path
lab=Path(os.environ['LAB']);base=Path(os.environ.get('IM01_ROOT',Path(__file__).resolve().parents[2]))
sys.path.insert(0,str(base/'research/im01'))
import run
p=lab/'raw/controls';src=p/'one_shot';out=p/'one_shot_resumed'
class Restart(run.native.Oracle):
    def __init__(self,*args,**kw):
        super().__init__(*args,**kw)
        assert self.pid==json.loads((src/'policy.json').read_text())['pid']
        for source,target in [(src/'checkpoint',self.cache),(src/'orbitals',self.root/'orbitals')]:
            target.mkdir(parents=True,exist_ok=True)
            for f in source.glob('*'):
                if f.is_file() and not f.name.endswith('.scf.json'):
                    import shutil
                    shutil.copyfile(f,target/f.name)
if __name__=='__main__':
    run.native.Oracle=Restart
    sys.argv=['adts-im01','qc/im01/inputs/precision.inp','--out',str(out)]
    sys.exit(run.main())
