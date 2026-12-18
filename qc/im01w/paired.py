"""Compare the cis gas and aqueous trajectories using identical EVD settings."""
from audit import *
def cis_pair():
    gas=raw/'cis_evd_gas';wat=raw/'cis_evd'
    assert (gas/'input.inp').read_bytes()==(wat/'input.inp').read_bytes().replace(b' ADTS-SOLV(Water-GC2)',b'')
    rg=read(gas/'result.json');rw=read(wat/'result.json')
    assert rg['protocol']!=rw['protocol']
    g=read(gas/'policy.json');w=read(wat/'policy.json')
    assert g['policy']==w['policy'] and g['options']==w['options'] and g['budget']==w['budget']
    assert g['plan']['surface_points']==0 and w['plan']['surface_points']==2360
    data=dict(gas_status=rg['status'],water_status=rw['status'])
    if not rg['connected'] or not rw['connected']:return data
    g,points=validate('cis_gas',gas/'checkpoint',rg)
    b,_=validate('cis_water',wat/'checkpoint',rw)
    with (out/'IM01W_cis_gas_profile.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=points[0],lineterminator='\n');writer.writeheader();writer.writerows(points)
    for f in (gas/'checkpoint').glob('*.json'):
        if f.name.endswith('.scf.json'):continue
        e=read(f)['electronic']
        assert e['dielectric'] is None and e['residual']<1.e-11
    keys=['barrier_minus','barrier_plus','E_TS_Eh','imag_cm1']
    data.update(gas=g,water=b,water_minus_gas={k:b[k]-g[k] for k in keys},gas_evd_minus_IM01={k:g[k]-float(ref['cis'][k]) for k in keys})
    save_json(out/'IM01W_CIS_PAIR.json',data)
    return data
if __name__=='__main__':print(cis_pair())
