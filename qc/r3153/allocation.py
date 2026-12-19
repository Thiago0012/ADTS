"""Post hoc allocation control. Evaluate Q02 without reserving 30% for R22.
Deny any key not present in the paired 96-call Q02 run. No native calls.
"""
from audit import *
from integrated_r314 import Session,Policy
from workflow import workflow

class Exact:
    def __init__(self,p):
        self.cache=p/'checkpoint'
        self.pid=read(p/'policy.json')['pid']
        self.els=native.driver.parse(p/'effective.inp')['elements']
        self.calls=0
    def key(self,x):
        return hashlib.sha256(self.pid.encode()+np.asarray(x,dtype='<f8').tobytes()).hexdigest()
    def eg(self,x):
        a=record(self.cache,self.pid,x)
        return a['E'],np.asarray(a['g'])
def run():
    rows=[]
    for p in sorted(raw.glob('G2s_*_Q02')):
        if not p.is_dir():continue
        policy=read(p/'policy.json')['policy']
        policy.update(fallback=False,refine_budget=64,irc_budget=64)
        oracle=Exact(p)
        x=np.asarray(native.driver.parse(p/'effective.inp')['geometry'])
        tag=read(p/'timing.json')['tag']
        s=Session(oracle,read(inputs/tag/'source.json')['m'],Policy(**policy),64)
        r=workflow(s,x,'optts','Q02')
        assert r['accounting']['native_new_evaluations']==0 and s.calls<=64
        matched=False
        if r['local']:
            check(oracle.cache,r['certificate'],1,s.pid)
            matched=compare(r['certificate'],prior(tag))['match']
        rows.append(dict(seed=tag,status=r['status'],logical=s.calls,matched=matched,physical=0))
        save_json(raw/(tag+'_allocation.json'),r)
    assert len(rows)==7
    table('ALLOCATION.csv',rows)
    print(rows)
if __name__=='__main__':run()
