"""Compile verified records after the scientific queue stops, without a new SCF."""
from audit import *
import subprocess
import platform,scipy,numba
gates={'scope':'IM01-W SC01 HF/STO-3G','base':'bbc27daa7838cc07b00cbc286ae93af320f676a2',
       'general_standard':False,'domain':{},'jobs':{},'diagnostics':{},'runtime':{
       'python':platform.python_version(),'scipy':scipy.__version__,'numpy':np.__version__,'numba':numba.__version__}}
for name in ['HCN','AlOH','SiOAl','SiOAl_anion','precision','two_seeds','SiH2O','SiOSi','SiOH4_refine']:
    msg=(raw/('plan_'+name+'.log')).read_text().strip()
    status='preflight_only' if 'plan passed' in msg else 'rejected'
    assert 'SC01' in msg or status=='preflight_only'
    gates['domain'][name]={'status':status,'message':msg}
for name in ['NH3','NH3_974','freq','opt','irc','cis','SiH2O_tight','SiH2O_nonplanar','SiH2O_path','SiOH4_refine']:
    s=audit(name)
    if (lab/'envio'/f'IM01W_{name}_audit.json').exists():
        assert s==read(lab/'envio'/f'IM01W_{name}_audit.json')
    gates['jobs'][name]=s
for n in ['SiOH4_590','SiOH4_974','SiOSi_350']:
    p=raw/n
    d=read(p/'data.json')
    status=records(p,d['grid'],d['protocol'])
    assert status['Eg']==len(d['points'])
    for row in d['points']:
        x=np.array(d['geometry'])+row['t']*np.array(d['vector'])
        f=p/'checkpoint'/(hashlib.sha256(d['protocol'].encode()+x.astype('<f8').tobytes()).hexdigest()+'.json')
        r=read(f)
        assert np.array_equal(row['gradient'],r['g']) and row['E']==r['E']
    pt=d['points'][0]
    status.update(grid=d['grid'],E=pt['E'],gR=pt['norm'],slope=pt['slope'],scope=d['status'],peak_KiB=d['peak_KiB'])
    for k in ['first_error','k_E','k_g','comparison']:
        if k in d:status[k]=d[k]
    gates['diagnostics'][n]=status
for f in raw.glob('review_*/classification.json'):
    a=read(f);c=a['certificate']
    check(f.parent/'checkpoint',c,c['index'],c['protocol'])
    assert a['accounting']['native_new_evaluations']==0
    gates['diagnostics'][f.parent.name]=dict(kind=c['kind'],freq=c['frequencies_cm1'],grad=c['gradient_norm'])
gates['gas_reference']=ref
A=gates['jobs']['NH3'];B=gates['jobs']['NH3_974']
gates['NH3_grid']={'dE_Eh':B['E']-A['E'],'max_abs_dcm':max(abs(np.subtract(B['freq_cm1'],A['freq_cm1'])))}
primary=read(raw/'NH3/result.json')
dup=read(raw/'duplicate/result.json')
assert dup['connected'] and len(dup['jobs'])==2 and not dup['accounting']['native_new_evaluations']
assert [len(dup['network'][k]) for k in ('saddles','nodes','edges')]==[1,2,1]
stages={}
for name in ('opt','freq','irc'):
    data=read(raw/name/'result.json')
    assert not data['accounting']['native_new_evaluations']
    stages[name]=compare(primary,data)
gates['replay']=dict(stages=stages,jobs=dup['jobs'],duplicate_network=dup['network'],new=0)
save_json(out/'IM01W_REPLAY.json',gates['replay'])
assert all(row['passed'] for row in gates['replay']['stages'].values())
assert len((raw/'check_inputs.log').read_text().splitlines())==4
gates['negative_controls']=(raw/'check_inputs.log').read_text().splitlines()

from breakdown import diagnostics
gates['overlap_diagnosis']=diagnostics()
gates['experimental']={}
for name,base in [('SiH2O_evd_ts','SiH2O_nonplanar'),('SiH2O_evd_path','SiH2O_path'),('cis_evd','cis')]:
    if not (raw/name/'result.json').exists():
        gates['experimental'][name]=dict(status='missing')
        continue
    s=audit(name)
    assert s['pid']!=gates['jobs'][base]['pid']
    assert (raw/name/'input.inp').read_bytes()==(raw/base/'input.inp').read_bytes()
    if s['local']:
        c=read(raw/name/'result.json')['certificate']
        c0=read(raw/'review_cis_b2c4969823'/'classification.json' if base=='cis' else raw/'SiH2O_nonplanar'/'result.json')['certificate']
        s.update(delta_ts_E_evd_Eh=c['E']-c0['E'],delta_ts_freq_evd_cm1=np.subtract(c['frequencies_cm1'],c0['frequencies_cm1']).tolist())
    if name=='SiH2O_evd_path':
        assert s['pid']==gates['experimental']['SiH2O_evd_ts']['pid']
    else:assert s['Eg']==s.get('new',s['Eg'])
    gates['experimental'][name]=s
si=read(raw/'SiOH4_refine/result.json')
gates['SiOH4_epochs']=[{k:j[k] for k in ['status','iterations','new_calls','gradient_norm','E','accepted_steps','rejected_steps','displacement_MW']} for j in si['optimization']['attempts'][0]['result']['epochs']]
rg=read(raw/'gas_check/result.json')
assert rg['connected'] and not rg['accounting']['native_new_evaluations']
assert rg['protocol']!=gates['jobs']['NH3']['pid']
assert abs(rg['certificate']['E']-float(ref['NH3_integrated']['E_TS_Eh']))<1e-11
gates['gas_check']={'status':rg['status'],'new':0}
from paired import cis_pair
gates["cis_pair"]=cis_pair()
from review import veto
gates["SiH2O_review"]=veto()
assert "full" in gates["SiH2O_review"]
save_json(out/'IM01W_GATES.json',gates)
