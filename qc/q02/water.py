from paths import *
from flow import examine,launch_test
if __name__=='__main__':
    assert all(read(raw/'G2'/tag/'comparison.json')['passed'] for tag in ['direct','chain'])
    assert read(raw/'ref/segment/data.json')['deviation']<.005
    examine('waterLaunch',seed('WT').replace('FREQ','ENGRAD'),launch_test)
    a=read(raw/'ref/waterLaunch/data.json')
    assert 'error' not in a and max(p['rigid'] for p in a['points'])<1.e-7
    assert all(t.get('rot_dg',0)<1e-7 for t in a['tests'])
    for label,n,task,cap in [('direct','WT','CONNECT',550),('chain','WTplus','OPTTS-CONNECT',560)]:
        p=run('G3/'+label,n,task,cap)
        if not (p/'run.adts/run.results/r314/result.json').exists():break
        b=metrics(p)
        save_json(p/'comparison.json',b)
        print(label,b.get('passed'),b.get('paired'),flush=True)
        if not b.get('passed'):break
