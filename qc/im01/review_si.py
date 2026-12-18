from native_cases import *
import laboratory
sys.path.insert(0,str(root/'research/im01'))
from workflow import workflow
laboratory.lab=raw/'audit/extended'
def review(tag):
    src=raw/'transfer'/tag
    old=read(src/'data.json')
    def check(d,s,x):
        assert s.pid==old['pid']
        r=workflow(s,x,integrator='trap_exp' if tag.endswith('resume') else 'bdf2')
        d.update(result=r,status=r['status'],success=r['connected'])
        assert r['status']=='transverse_review' and not r['connected'] and not r['irc']['edges']
        assert len(r['irc']['branches'])==4
    run('transfer/'+tag+'_review',(src/'job.inp').read_text(),Policy(**old['policy']),old['cap'],check,[src/'checkpoint'])
if __name__=='__main__':
    for tag in ('SiH2O_bdf','SiH2O_resume'):review(tag)
