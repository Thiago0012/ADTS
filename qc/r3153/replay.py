"""Regression of the final interface against exact E/g records, no new E/g permitted."""
from jobs3153 import *
from tempfile import TemporaryDirectory
def replay(p):
    prev=read(p/'result.json')
    case=inputs/read(p/'timing.json')['tag']
    with TemporaryDirectory(dir=raw.parent) as tmp:
        dst=Path(tmp)/'new'
        sys.argv=['adts-r315',str(case/'job.inp'),'--advanced',str(case/'spec.json'),
            '--out',str(dst),'--resume-from',str(p),'--replay-only']
        ret=main(r315=True)
        now=read(dst/'result.json')
        assert ret==read(p/'timing.json')['rc'] and now['accounting']['native_new_evaluations']==0
        keys='protocol status local connected classification certificate recovery candidates irc audit target'.split()
        for k in keys:assert prev.get(k)==now.get(k),(p.name,k)
        assert now['accounting']['attempted_new_Eg']==prev['accounting']['attempted_new_Eg']
        print('PASS',p.name,'exact replay',flush=True)
if __name__=='__main__':
    for p in sorted(raw.glob('*_ADV/timing.json')):
        if not (raw/(p.parent.name+'.replay')).exists():
            with (raw/(p.parent.name+'.partial')).open('w') as f,contextlib.redirect_stdout(f):
                replay(p.parent)
            (raw/(p.parent.name+'.partial')).rename(raw/(p.parent.name+'.replay'))
            print('OK',p.parent.name,flush=True)
