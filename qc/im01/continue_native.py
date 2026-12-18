"""Continue only interrupted IRC branches against Q02 inputs. Native exact keys."""
from native_cases import *

def extend(name,budget):
    src=raw/name;old=read(src/'data.json')
    assert old['status']=='budget_exhausted'
    p=Policy(**dict(old['policy'],irc_budget=budget))
    def act(d,s,x):
        assert s.pid==old['pid'] and np.array_equal(s.m,old['m'])
        r=execute(s,'optts-connect',x)
        assert np.array_equal(r['x'],old['result']['x'])
        assert all(a['key']==b['key'] and a['E']==b['E'] and a['g']==b['g']
                   for a,b in zip(old['measure'],s.native.measure[:len(old['measure'])],strict=True))
        d.update(start=x,result=r,status=r['status'],success=r['status']=='empirical_irc_agreement')
    return run(name+'_resume',(src/'job.inp').read_text(),p,budget,act,[src/'checkpoint'])
if __name__=='__main__':
    for name in sys.argv[1:]:
        if not (raw/(name+'_resume')/'data.json').exists():
            extend(name,2100)
