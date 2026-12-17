"""Strict read-only replay of the final driver algorithms on preserved E/g tables.
A missing key stops the replay. It is never an interpolated or electronic result.
"""
from evidence import *
from integrated_r314 import Session,execute,Policy,jsonable
from optts_r314 import Oracle,molecular_refine,Settings
from threadpoolctl import threadpool_limits
class Replay:
    def __init__(self,path,pid):
        self.cache=path
        self.pid=pid
        self.calls=0
    def key(self,x):return fingerprint_point(self.pid,x)
    def eg(self,x):
        p=self.cache/(self.key(x)+'.json')
        if not p.exists():raise KeyError(str(p))
        a=read(p)
        assert a['protocol']==self.pid and a['key']==self.key(x) and np.array_equal(x,a['x'])
        self.calls+=1
        return a['E'],np.array(a['g'])
def check(label):
    p=raw/label
    ref=result(p)
    s=read(p/'run.adts/run.summary.json')
    d=native.driver.parse(p/'run.inp')
    rp=Replay(p/'run.adts/.adts_work/run/checkpoint',s['protocol'])
    settings=read(p/'run.adts/run.results/r314/policy.json')['policy']
    ses=Session(rp,s['masses_amu'],Policy(**settings),d['budget'])
    with threadpool_limits(limits=d['threads']):
        a=jsonable(execute(ses,s['task'],np.array(d['geometry'])))
    assert ref['status']==a['status'] and ref['accounting']==a['accounting']
    assert ref['certificate']==a['certificate']
    if ref.get('irc'):
        for prev,b in zip(ref['irc']['branches'],a['irc']['branches'],strict=True):
            assert prev['path']==b['path'] and prev['endpoint']==b['endpoint']
    return dict(new_native=0,exact_lookups=rp.calls,status=a['status'],protocol=s['protocol'],
                matched='certificate, accounting, status and every IRC path and endpoint where present')
def silicon(tag):
    d=raw/('ref/SiD' if tag=='Q02d' else 'ref/SiC')
    s=read(d/'data.json')
    rp=Replay(d/'checkpoint',s['protocol'])
    base=Replay(raw/'ref/Si/checkpoint',s['protocol'])
    def eg(x):
        if rp.key(x) in s['replayed']:
            return (base if (base.cache/(rp.key(x)+'.json')).exists() else prior).eg(x)
        return rp.eg(x)
    prior=Replay(raw/'ref/SiC/checkpoint',s['protocol'])
    o=Oracle(eg,budget=180)
    with threadpool_limits(limits=2):
        r=molecular_refine(o,np.array(s['x']),np.array(s['m']),settings=Settings(gtol=1e-5,ctol=1e-6,h=.003,radius=.08,maxiter=60,maxdist=4.,transverse_correction=tag=='Q02d'),min_pair_bohr=.35)
    ref=s['policies'][tag]
    assert r['status']==ref['status'] and r['new_calls']==ref['new_calls'] and np.array_equal(r['x'],ref['x'])
    return dict(new_native=0,exact_lookups=rp.calls+base.calls+prior.calls,status=r['status'],protocol=s['protocol'],matched='status, cost, final geometry')
if __name__=='__main__':
    rows={}
    for p in sorted(raw.glob('G[123]/*/run.adts/run.summary.json')):
        label=p.parents[1].relative_to(raw).as_posix()
        if not 'base_' in label:
            rows[label]=check(label)
            print(label,rows[label]['status'],flush=True)
    for tag in ('Q02c','Q02d'):rows[tag]=silicon(tag)
    save_json(raw/'G5/replay.json',rows)
