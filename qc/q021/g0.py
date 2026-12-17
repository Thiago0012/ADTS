from common import *
from replay import Replay
base=root/'qc/q02'
d=read(base/'Q02_MANIFEST.json')
folder=Path('/workspace/shared/downloads/Q02')
for path,row in d['files'].items():assert sha(root/path)==row['sha256']
assert sha(folder/'Q02_RESULTS_FINAL.csv')==sha(base/'results/Q02_RESULTS.csv')
checks={}
for f in ['Q02_G4.zip','Q02_ref.zip','Q02_G5.zip','Q02_G1.zip','Q02_G3.zip']:
    assert sha(folder/f)==d['external'][f]['sha256']
    with zipfile.ZipFile(folder/f) as z:
        assert z.testzip() is None
        for k in z.namelist():assert (old/k).read_bytes()==z.read(k)
        checks[f]=len(z.namelist())
src=Path(os.environ['SRC'])
for path in [*src.glob('**/*.json'),*base.glob('results/*.json')]:
    a=read(path);print(path.name,len(a),list(a)[:5])
for p in [old/'G4/history/replay.inp',src/'HF_TS2_Q02_replay.inp']:
    f=native.driver.parse(p)
    m=read(old/'G4/history/HF_TS2.summary.json')
    assert (f['charge'],f['mult'],f['elements'])==(0,1,m['elements'])
    checks[p.name]=float(np.max(abs(np.array(f['geometry'])-m['geometry_bohr'])))
assert checks['replay.inp']<1e-14
s=read(old/'ref/Si/data.json')
x=np.array(s['x'])
p=read(old/'ref/Si/checkpoint'/(key(s['protocol'],x)+'.json'))
cs=p.pop('checksum');assert ident(p)==cs and p['g']==s['points'][0]['g'] and p['x']==s['points'][0]['x']
checks.update(E=p['E'],g=norm(p['g']),delta_g=norm(p['g']-np.loadtxt(old/'G4/history/HF_TS2.grad')),delta_E=abs(p['E']-m['E']))
assert checks['delta_g']<1e-6 and checks['delta_E']<1e-7
for tag in ('Q01','Q02','Q02c','Q02d'):
    t=read(old/f'G4/{tag}.json')
    assert t['cap']==180 and not t['success']
    checks[tag]=dict(status=t['status'],calls=t['new_calls'],g=t['gradient'])
for tag in ('rerun','math_results'):
    a=read(raw/f'G0/{tag}.json')
    assert a['groups']==10 and all(b['passed'] for b in a['results'].values())
    checks[tag]=a['results']['metric_TR_24_cases']
save_json(raw/'G0/integrity.json',checks)
print(checks)
