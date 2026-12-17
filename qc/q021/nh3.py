from common import *
from replay import check
# The reference module resolves its files through the original frozen archive.
import replay
replay.raw=old
a={}
for k in ['G1/TSplus','G1/TSminus','G1/TSmix','G1/TSstable','G1/rot','G1/TShold','G3/chain']:
    p=old/k
    r=read(p/'run.adts/run.results/r314/result.json')
    s=read(p/'run.adts/run.summary.json')
    h=read(p/'run.adts/run.results/r314/policy.json')['policy']
    o=replay.Replay(p/'run.adts/.adts_work/run/checkpoint',s['protocol'])
    ses=Session(o,s['masses_amu'],Policy(**h),s['r314_accounting']['budget'])
    d=native.driver.parse(p/'run.inp')
    with threadpool_limits(limits=2):q=execute(ses,'optts',np.array(d['geometry']))
    c=q['certificate'];ses.verify(q['x'],c)
    b=match(jsonable(c),cert('WT' if k.startswith('G3') else 'TS'))
    assert b['passed'] and b['max_dcm']<.1 and jsonable(c)==r['certificate']
    a[k]=dict(**b,lookups=o.calls,g=c['gradient_norm'],freq=c['frequencies_cm1'][0],pid=o.pid)
save_json(raw/'G1/nh3.json',a);print('7/7 exact')
