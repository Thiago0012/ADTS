"""Check raw numerical records and volume counts, keep incomplete and invalid records visible."""
from solv_native import *
import csv
def load(p):return json.loads(p.read_text())
def table(p,rows):
    with (out/p).open('w') as f:
        writer=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        writer.writeheader();writer.writerows(rows)
def valid(z):
    assert z['residual']<1e-11
    s=z['scf_control']
    assert abs(s['delta_energy_Eh'])<1e-10 and s['metric']['driver']=='evd'
    assert s['metric']['metric_2']<=1e-10 and min(s['orbital_gaps_Eh'])>0
def grids():
    baseline=load(out/'S0_SC01.json')
    rows=[]
    ids={}
    for p in raw.rglob('*.json'):
        a=load(p)
        if 'settings' not in a:continue
        if 'out' not in a:raise RuntimeError(str(p))
        valid(a['out'])
        if 'invalid_series' not in p.parts:ids[a['id']]=a
    for p in sorted(out.glob('S2*.json')):
        a=load(p)
        last=None
        for i,r in enumerate(a['samples']):
            row=dict(case=a['case'],charge=a['q'],n=r['n'],status=r['status'],charts=r.get('count'),E=r.get('E'),
                     gnorm=r.get('gnorm'),Epol=r.get('polarization'),cycles=r.get('cycles'),scf_s=r.get('scf_s'),
                     elapsed=r.get('elapsed'),peak_KiB=r.get('peak'),dE_prev=None,dg_prev=None,dE_SC01=None,dg_SC01=None,
                     dTr=None,metric2=None,torque=None,force=None)
            if r['status']=='PASS':
                rec=ids[r['id']]
                assert rec['settings']['surface_n']==r['n'] and rec['out']['E']==r['E']
                assert rec['out']['solvent_meta']['surface_points']==len(a['x'])*r['n']
                assert np.array_equal(a['x'],rec['x']) and np.array_equal(rec['g'],r['g'])
                assert rec['settings']['charge']==a['q']
                g=np.array(rec['g'])
                z=rec['out']
                row.update(dTr=abs(z['density_trace']-z['electrons']),metric2=z['scf_control']['metric']['metric_2'],
                           torque=norm(np.cross(np.array(a['x'])-np.mean(a['x'],axis=0),g).sum(0)),force=norm(g.sum(0)))
                if last:row.update(dE_prev=r['E']-last['E'],dg_prev=norm(g-last['g']))
                prev=baseline.get(a['case'])
                if isinstance(prev,list):
                    b=prev[i]
                    assert b['n']==r['n'] and np.array_equal(b['x'],a['x'])
                    row.update(dE_SC01=r['E']-b['E'],dg_SC01=norm(g-b['g']))
                last=r
            rows.append(row)
    table('SOLV_MATRIX.csv',rows)
    return rows
def spectral():
    tests=work/'solv_tests'
    rows=[]
    for case in ['H2O','trans','NH3','cis']:
        path=out/(('continued_' if case in ['H2O','trans'] else '')+f'Q01_{case}_350.json')
        a=load(path)
        for n in ([350,590] if case in ['trans','cis'] else [350]):
            if n==590:
                a=load(tests/(case+'590')/'result.json')
                dump(out/f'SC02_{case}_590.json',a)
            c=a.get('certificate') or {}
            valid_cert=spectrum_ok(c)
            if valid_cert:
                assert c['index']==int(case!='H2O')
                H=np.asarray(c['projected_hessian'])
                w=np.linalg.eigvalsh(H)
                assert norm(H-H.T)<1e-10 and len(w)==3*len(c['masses_u'])-6
                assert c['gradient_norm']<=1e-5 and np.count_nonzero(w<0)==c['index']
                np.testing.assert_allclose(c['frequencies_cm1'],np.sign(w)*np.sqrt(abs(w))*c['conversion_cm1'],atol=1e-7)
                U=np.array(c['cartesian_modes'])
                assert norm(U.T@(np.repeat(c['masses_u'],3)[:,None]*U)-np.eye(len(w)))<1e-8
                for s in a.get('symmetry',[]):assert s['dH']<=1e-5 and s['dcm']<=.05
            rows.append(dict(case=case,n=n,qualified=valid_cert,status=c.get('status'),index=c.get('index'),
                             g=c.get('gradient_norm'),E=c.get('E'),indicator=c.get('error_indicator'),
                             cm1=c.get('frequencies_cm1'),requests=c.get('oracle_requests')))
    table('SOLV_SPECTRA.csv',rows)
    return rows
def final():
    rows=grids()
    checks=spectral()
    data=load(out/'S1_MATH.json')
    assert all(v['passed'] for v in data['probes'].values())
    metrics=[load(out/f'S1_{k}.json')['stats'] for k in ('H2O','NH3','trans')]
    assert all(z['dE']<=1e-9 and z['dg']<=1e-7 for z in metrics)
    n={}
    for p in raw.rglob('*.json'):
        a=load(p)
        if 'settings' in a:
            k=p.relative_to(raw).parts[0]
            n[k]=n.get(k,0)+1
    for p in (work/'solv_tests').glob('*/result.json'):
        d=load(p)
        n[p.parent.name]=d['accounting']['native_new_evaluations']
        for f in (p.parent/'checkpoint').glob('*.scf.json'):
            valid(load(f)['electronic'])
    assert sum(n.values())<=450
    assert sum(z['status']=='PASS' for z in rows)==19
    assert len(checks)==6 and all(r['qualified'] for r in checks)
    assert n.get('mode')==18
    assert all(z['raw_difference']<1e-12 and abs(z['dg'])<1e-8 and abs(z['dH'])<1e-6
               for z in data['zero'])
    for case in ['H2O','NH3','trans']:
        pc=load(out/f'S3_{case}.json')
        assert abs(pc['partial_difference'])<1e-7 and max(abs(f['delta']) for f in pc['fock_check'])<1e-8
        for s in pc['stats'].values():
            assert len(s['samples'])==4
            for record in s['samples']:
                last=record['trace'][-1]
                assert max(last['norm'],last['physical'])<=1e-10 and last['dE']<=1e-12 and last['dg']<=1e-10
    for case in ['trans','cis']:
        test=load(out/f'MODE_{case}.json')
        assert len(test)==4
        for r in test:
            assert max(r['dE_minus'],r['dE_plus'],r['curvature_G'],r['curvature_E'])<0
            assert np.prod(r['delta_torsion_rad'])<0
    result=dict(SC02_GEOMETRY_PASS_SELECTED='PASS',SC02_LINEAR_PASS='INCONCLUSIVE',
        SC02_PHYSICAL_CALIBRATION_PASS='OUT_OF_SCOPE',universal_default=False,
        SC02_quadrature_universal='INCONCLUSIVE',large_system_590_974='INCONCLUSIVE',
        S2_original_grid_labels_590_974='FAIL',S2v2_metadata_validation='PASS',
        S3_atomic_pcg_pilot='PASS',S3_production='OUT_OF_SCOPE',SC02_IRC='OUT_OF_SCOPE',
        attempted=n,total=sum(n.values()),invalid_labels=n['invalid_series'],
        synthetic_probe_count=len(data['probes']),selected_spectra=checks)
    dump(out/'SOLV_GATES.json',result)
if __name__=='__main__':final()
