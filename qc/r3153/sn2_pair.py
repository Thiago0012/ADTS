"""Retrospective equal logical cap inside the range 126..142.
All calls are strict E/g replay. No tuning of scientific thresholds."""
from jobs3153 import *
from tempfile import TemporaryDirectory
prev=raw/'G3_SN2_rechart_ADV'
b=read(prev/'result.json')
def test(variant):
    with TemporaryDirectory(dir=raw.parent) as work:
        folder=Path(work)
        path=folder/'input.inp'
        path.write_text((prev/'input.inp').read_text().replace('budget 175','budget 140'))
        spec=read(prev/'manifest.json');spec.update(variant=variant,budget=140)
        save_json(folder/'spec.json',spec)
        sys.argv=['adts-r315',str(path),'--advanced',str(folder/'spec.json'),'--resume-from',str(prev),
                  '--replay-only','--out',str(folder/'out')]
        code=main(r315=True)
        r=read(folder/'out'/'result.json')
        assert r['accounting']['native_new_evaluations']==0
        assert code==(0 if variant=='rechart' else 2)
        save_json(raw/('SN2_140_'+variant+'.json'),r)
        return r
old,rebased=map(test,('combined','rechart'))
assert not old['local'] and rebased['local'] and rebased['certificate']==b['certificate']
assert old['recovery']==rebased['recovery'][:len(old['recovery'])]
c=b['certificate']
x=np.asarray(c['geometry_bohr']);v=np.asarray(c['unstable_mode'])
def bonds(y):return norm(y[4:6]-y[0],axis=1)
d=(bonds(x+.0001*v)-bonds(x-.0001*v))/.0002
assert np.prod(d)<0
result=dict(retrospective=True,budget=140,physical=0,prefix_equal=True,
    costs=[a['accounting']['attempted_new_Eg'] for a in (old,rebased)],
    decisions=[a['classification'] for a in (old,rebased)],
    E_Eh=c['E'],freq_cm1=c['frequencies_cm1'][0],grad_Eh_bohr=c['gradient_norm'],
    r_CCl_angstrom=bonds(x)*A,d_r_CCl_dq=d,min_singular=min(next(i['overlap'] for i in b['recovery'] if i['action']=='rechart')))
save_json(out/'SN2_140.json',result)
print(result)
