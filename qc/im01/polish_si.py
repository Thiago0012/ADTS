"""Demand the same IM01 position test from a Si(OH)4 saddle as from small probes."""
from native_cases import *
import laboratory
sys.path.insert(0,str(root/'research/im01'))
from implicit import center
laboratory.lab=raw/'bridge'
prior=raw/'bridge/SiOH4_profile'
def refine_local(d,s,x):
    assert s.pid==previous['pid']
    a=previous['certificate']
    x=np.array(a['geometry_bohr'])
    r=center(s,x)
    d.update(result=r,status=r['status'],success=r['status']=='index1')
if __name__=='__main__':
    previous=read(prior/'data.json')
    if (previous['status']=='local_only_position_unresolved' and previous['shift']<=.1
            and not (raw/'bridge/SiOH4_center/data.json').exists()):
        run('bridge/SiOH4_center',(prior/'job.inp').read_text(),Policy(**previous['policy']),
            previous['logical']+122,refine_local,[prior/'checkpoint'])
