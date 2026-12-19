"""Post-run regression. Replay only, no new E/g on a cache miss."""
from base import *
from run import main
from tempfile import TemporaryDirectory
def check(folder):
    d=read(folder/'metrics.json')
    q=here/'inputs'/d['case']
    arm=d['arm']
    flags=['--optimizer',arm] if arm in ('Q02','AB') else ['--advanced',str(q/(arm+'.json'))]
    with TemporaryDirectory(dir=raw.parent) as tmp:
        p=Path(tmp)/'test'
        sys.argv=['adts-r315',str(q/'job.inp'),'--out',str(p),'--resume-from',str(folder),'--replay-only',*flags]
        assert main(r315=True)==d['code']
        old=read(folder/'result.json');new=read(p/'result.json')
        assert new['accounting']['native_new_evaluations']==0
        assert old['accounting']['attempted_new_Eg']==new['accounting']['attempted_new_Eg']
        for key in ['local','status','protocol','certificate','classification','recovery']:
            assert old.get(key)==new.get(key),(folder,key)
        print('PASS',folder.name)
if __name__=='__main__':
    paths=sorted(raw.glob('*/metrics.json'))
    assert len(paths)==16
    for f in paths:check(f.parent)
