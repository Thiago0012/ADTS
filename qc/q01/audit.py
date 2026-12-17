"""Offline audit, including the original failed jobs, exact hashes and oracles."""
from analyze import *
from freq_r314 import spectrum_ok
import platform, scipy,numba,subprocess
from search_r9 import ident
from native_dispatch_r314 import fingerprint
from collections import Counter
def git(*a):return subprocess.check_output(['git',*a],cwd=here).decode().strip()
def audit():
    checks=Counter()
    for f in sorted(raw.rglob('run.results/manifest.json')):
        for item in load(f)['files']:
            p=f.parent/item['path']
            if not p.exists():p=f.parent.parent/item['path']
            assert sha(p)==item['sha256'] and p.stat().st_size==item['bytes'],p
            checks['manifest_entries']+=1
        checks['manifests']+=1
    for f in raw.rglob('checkpoint/*.json'):
        data=load(f);checksum=data.pop('checksum')
        assert ident(data)==checksum and f.name.startswith(data['key']),f
        checks['checkpoints']+=1
    for f in raw.glob('ref/*/data.json'):
        d=load(f)
        for i,pt in enumerate(d['points']):
            a=load(f.parent/'checkpoint'/(pt['key']+'.json'))
            assert pt['g']==a['g'] and pt['E']==a['E']
            if pt['x']!=a['x']:
                assert d['label']=='strain' and i==0
                pt['x']=a['x']
                d['x']=a['x']
                save_json(out/'Q01_STRAIN_CORRECTED.json',d)
                checks['diagnostic_coordinate_errata']+=1
            checks['reference_samples']+=1
    for f in sorted(raw.rglob('r314/result.json')):
        assert f.read_bytes()==(f.parent/'progress.json').read_bytes(),f
        checks['matching_progress']+=1
        d=load(f)
        if not d['version'].endswith('Q01'):continue
        p=f.parents[2]
        if 'previous_results' in f.parts:continue
        s=load(p/'run.summary.json')
        if not s['exit_code']:
            c=d['certificate']
            assert spectrum_ok(c)
            assert norm(c['samples'][0]['g'])<=1e-5 and max(c[k] for k in ['relative_residual','rigid_leakage','metric_error','orthogonality_error'])<=1e-10
            assert c['protocol']==s['protocol']
            for a in c['samples']:
                key=hashlib.sha256(c['protocol'].encode()+arr(a['x'],dtype='<f8').tobytes()).hexdigest()
                rec=load(p/'.adts_work/run/checkpoint'/(key+'.json'))
                assert all(a[k]==rec[k] for k in ('E','g','x'))
                checks['matched_samples']+=1
        else:assert not d.get('certificate') or d['certificate']['kind']=='unconfirmed'
    base='3cccfe2970ce6b6a7adb42b4d2852bc1edd7cdfa'
    unchanged=git('diff','--name-only','--diff-filter=MD',base,'--','engine')
    assert not unchanged,unchanged
    for f in ['integration_results.json','integration_evidence.json']:
        assert sha(raw/'initial'/f)==sha(Path(os.environ['PKG'])/f)
    g0=[r for tag in ['P01','Q01'] for r in load(raw/f'G0/{tag}.json')]
    assert all(r['dE']==0 and not r['dg'] for r in g0)
    assert load(raw/'negative/disk/same_resume.json')['exit_code']==0
    assert all(load(raw/f'negative/disk/{test}_resume.json')['exit_code']==2 for test in ['locked','changed'])
    assert not (raw/'P01/failed/run.adts/run.results/r314/result.json').exists()
    assert load(raw/'negative/failed/run.adts/run.results/r314/result.json')['status']=='incomplete'
    assert load(raw/'negative/budget/run.adts/run.results/r314/result.json')['status']=='BudgetExhausted'
    for f in ('NH3','TS','H2','W'):
        for v in ('P01','R22'):
            assert sha(raw/f'{v}/{f}/run.inp')==sha(raw/f'Q01/{f}/run.inp')
    replay=load(raw/'checks/replay.json')
    orig=load(raw/'checks/NH3_SC01_replay.json')
    w=arr(replay['eigenvalues'])
    historical=arr(orig['frequencies_cm1'])
    delta=max(abs(historical-arr(replay['frequencies_cm1'])))
    adjusted=max(abs(historical*CM/5140.487-arr(replay['frequencies_cm1'])))
    assert delta<=.000115 and adjusted<=1e-6
    catalog={}
    for case,n in zip(load(here.parent/'catalog.json')['cases'][:2],['H2','TS']):
        c=load(raw/f'Q01/{n}/run.adts/run.results/r314/result.json')['certificate']
        de=abs(c['E']-case['energy'])
        df=max(abs(arr(c['frequencies_cm1'])-case['frequencies']))
        catalog[n]=dict(dE=de,max_dcm=df,passed=de<=case['energy_tol'] and df<=case['freq_tol'] and c['gradient_norm']<=case['max_gradient'])
    controls={}
    for a,b,i in [('one','NH3',0),('adaptive','NH3',0),('chol','NH3',0),('warm','NH3',1),('mesh974','W',0),('xcTight','DFT',0)]:
        y=load(raw/f'ref/{a}/data.json')['points'][i]
        z=load(raw/f'ref/{b}/data.json')['points'][0]
        controls[a]=dict(dx=norm(arr(y['x'])-z['x']),dE=y['E']-z['E'],dg=norm(arr(y['g'])-z['g']))
    stability={}
    for n in ('TS','WT'):
        f=next((raw/f'G0/{n}_stability/run.adts/.adts_work/run/checkpoint').glob('*.scf.json'))
        stability[n]=load(f)['electronic']['scf_control']['stability']
    rows=list(csv.DictReader(open(out/'Q01_RESULTS.csv')))
    checks['attempts']=sum(int(a['new']) for a in rows)
    checks['new_scf_records']=sum(int(a['new_scf']) for a in rows)
    assert checks['attempts']<=850
    save_json(out/'Q01_AUDIT.json',dict(counts=dict(checks),catalog=catalog,controls=controls,stability=stability,
        replay_cm=delta,adjusted_cm=adjusted,python=platform.python_version(),numpy=np.__version__,
        scipy=scipy.__version__,numba=numba.__version__,CM=CM,fingerprint=fingerprint(),base=base,
        original_engine_files_changed=unchanged.splitlines(),angular={n:load(raw/f'ref/angular{n}/data.json')['angular'] for n in ['DFT','XT']}))
if __name__=='__main__':audit()
