"""Mechanical assertions and scoped decisions. Must run after audit and exact replay."""
from common import *
import csv
from collections import Counter
def table(n):
    with (out/(n+'.csv')).open() as stream:return list(csv.DictReader(stream))
def main():
    jobs=table('RESULTS')
    by={r['job']:r for r in jobs}
    p=read(out/'PAIRED.json')
    rows=table('ABLATION')
    assert len(by)==len(jobs)==len(list(raw.glob('*/timing.json')))
    assert not list(raw.glob('*.partial'))
    assert all((raw/(k+'.replay')).exists() for k in by if k.endswith('_ADV'))
    assert all(set(v)=={'ADV','Q02'} for v in [p['G2'],p['G2p'],p['G2s']])
    for group,n in [('G2',6),('G2p',7),('G2s',7)]:
        assert all(k['N']==n for k in p[group].values())
    assert p['G2']['ADV']['success']==p['G2']['Q02']['success']==6
    holdout=[i for i in rows if i['set']=='holdout']
    assert len(holdout)==384 and all(i['false']=='False' for i in holdout)
    assert not any(i['success']=='True' for i in holdout if i['case'].split('_')[0] in ('soft','alias','residual'))
    trials=[i for i in rows if i['set']=='holdout' and i['arm']=='combined']
    assert len(trials)==64
    for k,v in by.items():
        assert v['rc'] in ('0','2') and int(v['logical'])<=int(v['cap'])
        if v['local']=='True':
            assert float(v['grad_Eh_bohr'])<=1.e-5 and float(v['imag_cm1'])<0
        if v['connected']=='True':assert v['local']=='True'
    assert all(row['local']=='True' for k,row in by.items() if k.startswith('G4_'))
    assert by['G3_SiH2O_ADV']['connected']=='False'
    assert not read(here/'reference_data/SiH2O_evd_path.json')['audit']['supported']
    assert all((raw/f'G3_plan_{n}/refusal.json').exists() for n in ['SiOAl','SiOAl_anion'])
    assert all((raw/f'G3_plan_{n}/proposals.json').exists() for n in ['SiOAl','SiOAl_anion','SiOSi_350'])
    assert sum(int(r['Egs']) for k,r in by.items() if 'sc02' in k)<=100
    total=sum(int(r['Egs']) for r in jobs);assert total<=3500
    connect={}
    for k,r in by.items():
        if r['connected']=='True':
            t=read(out/(r['tag']+'_targets.json'))
            assert not t['wrong_goal']['match'] and not t['same_side']['match']
            connect[k]={a:b['match'] for a,b in t.items()}
    seed=[j for k,j in by.items() if k.startswith(('G2_','G2p_')) and k.endswith('_ADV')]
    adv={k:r['classification'] for k,r in by.items() if r['arm']=='ADV'}
    report=dict(decision='CONDITIONAL',default_change=False,scope='HF/STO-3G, labeled inputs, empirical local certification',
        G0='PASS base, EVD, existing tests and input guards',G1='NO_GENERAL_GAIN',holdout=p['holdout'],
        G2='EXPERIMENTAL_QUALIFIED_SELECTED',primary={k:p[k] for k in ('G2','G2p','G2s')},
        matched_adv_13=dict(max_abs_dE=max(float(j['dE_Eh']) for j in seed),max_MW=max(float(j['MW']) for j in seed),
            min_overlap=min(float(j['overlap']) for j in seed),max_delta_frequency=max(float(j['max_df_cm1']) for j in seed)),
        G3={k:v for k,v in adv.items() if k.startswith('G3')},G3_geometry_only=dict(SiOSi='plan only',
            SiOAl='SC01 refused',SiOAl_anion='SC01 refused',AlOAl='no geometry'),
        G4={k:v for k,v in adv.items() if k.startswith('G4')},
        G5={k:v for k,v in adv.items() if k.startswith('G5')},endpoint_tests=connect,
        preserved_veto='SiH2O transverse_review, no new IRC',G6='check external remote.txt, COMMIT.txt and receipt hashes',
        jobs=len(by),exact_advanced_replays=len(adv),physical_Eg=total,maximum_Eg=3500,
        peak_process_KiB=max(int(j['peak']) for j in jobs),max_scf_residual=max(float(j['max_scf_residual']) for j in jobs),
        protocol_counts=dict(Counter(i['classification'] for i in jobs)))
    if (out/'WATER_EXTRA.json').exists():report['supplement_SC01']=read(out/'WATER_EXTRA.json')
    save_json(out/'GATES.json',report)
    print(total,len(by),report['G3'],report['G4'],report['G5'],report['endpoint_tests'])
if __name__=='__main__':main()
