"""Complete interrupted stencils from immutable, exact per-geometry records only."""
from solv_hess import *
import solv_hess
def recover(case):
    p=out/f'Q01_{case}_350.json'
    initial=json.loads(p.read_text())
    if 'per-case budget' not in initial.get('error',''):return
    tmp=raw/'resumed'
    tmp.mkdir(exist_ok=True)
    solv_hess.out=tmp
    old=initial['calls']
    # Reserve non-Q01 probes including four large geometries and ten corrected grids.
    total=sum(len(list(d.glob('*.json'))) for d in (raw/'Q01').iterdir())
    available=450-144-total
    if available<=0:return
    qualify(case,350,old+min(available,35))
    d=json.loads((tmp/p.name).read_text())
    d.update(continued_from=p.name,new=d['calls']-old,reused=old)
    dump(out/('continued_'+p.name),d)
if __name__=='__main__':
    for case in ['trans','H2O','NH3','cis']:recover(case)
