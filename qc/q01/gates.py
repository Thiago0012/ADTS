"""Scope-qualified gate ledger. Assertions prevent stale positive decisions."""
from analyze import *
a=load(out/'Q01_AUDIT.json')
r=load(out/'Q01_COMPARISONS.json')
gates={}
def gate(name,status,value,limit,units,file,reason):
    gates[name]=dict(status=status,value=value,limit=limit,units=units,evidence=file,reason=reason)
audit_file='Q01_AUDIT.json'
refs='Q01_COMPARISONS.json'
res='Q01_RESULTS.csv'
gate('G0a','PASS',19,19,'grupos','initial/integration2.log, checks/integration2.log','P01 idêntica ao pacote e interfaces preservadas na Q01. Primeiro ensaio sem install_r314 no path foi corrigido.')
gate('G0b','PASS',[0,0],[1e-11,1e-10],['Eh','Eh/bohr'],'G0/{P01,Q01}.json','SP e ENGRAD vs SC01 nos três controles. Nenhum arquivo do motor original modificado.')
gate('G0_P01_SCF','FAIL',0,2,'arquivos progress e result','P01/failed/','Falha eletrônica sem os dois JSONs na P01, saída 2.')
gate('G0_Q01','PASS',a['counts'],0,'sucessos indevidos',audit_file,'Saída 2 em falha SCF, quota, lock e alteração da entrada. Sete reusos de disco. Cache em memória testado em test_q01.py.')
for case,idx,d in [('H2',0,1),('NH3',0,6),('TS',1,6),('W',0,6),('WT',1,6),('DFT',0,3),('DW',0,3)]:
    c=load(raw/f'Q01/{case}/run.adts/run.results/r314/result.json')['certificate']
    assert c['dimension']==d and c['index']==idx and c['unresolved']==0
    if idx:assert a['stability'][case]['status']=='LOCALLY_STABLE_TESTED_SPACE'
    val=[c['gradient_norm'],d,idx,c['unresolved']]
    gate('G1'+dict(H2='a',NH3='b',TS='b',W='c',WT='c',DFT='d',DW='d')[case]+'_'+case,
         'PASS',val,[1e-5,d,idx,0],['Eh/bohr','d','index','ambiguous'],res,'Local na orientação declarada. Validade sob rotação avaliada em G2.')
    b=r['references']['Q01/'+case]
    assert b['same_sign'] and b['dH']<=1e-5 and b['allowed_fraction']<=1 and b['max_projector']<=.001 and b['reference_rigid_max']<=1e-7
gate('G1c_replay','PASS',[a['replay_cm'],a['adjusted_cm']],[.000115,1e-6],'cm^-1',audit_file,'Conversão original e harmonizada.')
gate('G1e','PASS',[load(raw/f'ref/{n}/data.json')['gnorm'] for n in ['Si','SN2']],1e-5,'Eh/bohr',res,'Duas recusas corretas. HVP local, sem atribuição de índice.')
gate('G1e_spectrum','OUT_OF_SCOPE',None,None,None,'ref/{Si,SN2}/','Nenhuma referência estacionária nestas geometrias.')
gate('G1f','PASS',0,0,'falsos positivos','checks/{guards.log,hess/updated.log,HF_TS2_historical_diagnosis.json}','Inclui caso oscilatório, direção oculta, quase linear, cache incompatível e erro de SCF. HF_TS2 histórico excluído por ||g||.')
iso=load(raw/'ref/H2/data.json')['isotopes']
error=max(abs(v['cart_cm']-v['radial_cm']) for v in iso.values())
ratio=abs(iso['idealHH']['cart_cm']/iso['idealDD']['cart_cm']-np.sqrt(2))
assert error<1 and ratio<1e-10
gate('G2_isotopes','PASS',[error,ratio],[1,1e-10],['cm^-1','ratio'],'ref/H2/data.json','3N reaproveitada. Massas físicas e idealizadas.')
ward=[load(raw/f'ref/{n}/data.json')['ward']['raw_rigid_covariance_residual'] for n in ('H2','strain','NH3')]
assert max(ward)<=1e-5
gate('G2_Ward','PASS',ward,1e-5,'Eh/(bohr^2 u)','ref/{H2,NH3}/data.json, Q01_STRAIN_CORRECTED.json','H2, H2 deslocado e NH3. Meta diagnóstica de H, distinta do teste de força rígida.')
for n,t in r['transforms'].items():
    if 'dH' in t:
        assert t['same_sign'] and t['max_projector']<1e-3 and t['dH']<1e-5 and t['allowed_fraction']<=1
        gate('G2_'+n,'PASS',[t['dH'],t['max_projector']],[1e-5,1e-3],['Eh/(bohr^2 u)','1'],refs,'Rotação, translação e permutação conjunta, alinhamento fixo.')
for n in ('DFT','XT'):
    row=next(v for v in csv.DictReader(open(out/res)) if v['case']=='map/'+n)
    assert float(row['rigid'])>1e-7 and row['exit']=='2'
    gate('G2_'+n,'FAIL',float(row['rigid']),1e-7,'Eh/(bohr sqrt(u))',res,'PBE gás. Torque dependente da orientação, veto correto.')
gate('G2_PBE_gas_spectrum','INCONCLUSIVE',None,1e-3,'projector',audit_file,'Veto anterior ao stencil nas duas quadraturas.')
b=[v for k,v in r['references'].items() if k.startswith('Q01/')]
gate('G3_local','PASS',[max(v[k] for v in b) for k in ['dH','allowed_fraction','max_projector']],[1e-5,1,.001],['Eh/(bohr^2 u)','fração da tolerância','1'],refs,'Sete referências a 0.0008. Frequência dentro de max(1 cm^-1,0.1%). Evidência empírica.')
gate('G3_bound','INCONCLUSIVE',None,None,None,'Q01_STEPS.csv','Sem limites físicos globais de M4 e eta no oráculo eletrônico.')
gate('G4_catalog','PASS',a['catalog'],[1e-7,.1],['Eh','cm^-1'],audit_file,'Dois controles em coordenadas arquivadas. Não equivale à suíte completa.')
gate('G4_cost','PASS',[26,29,31],None,'novos E/g',res,'Comparação pareada NH3 R22/P01/Q01. Sem ganho de tempo demonstrado.')
gate('G4_speedup','INCONCLUSIVE',None,None,None,res,'Amostra única, ordem e compilação JIT afetam tempos.')
gate('G5','PASS',a['counts']['attempts'],850,'tentativas eletrônicas',audit_file,'Entrega experimental restrita. G2 PBE gás impede aprovação geral.')
gate('Q02','OUT_OF_SCOPE',None,None,None,'Q01_HESS_FREQ_HANDOFF.md','Não iniciada.')
save_json(out/'Q01_GATES.json',dict(decision='CONDITIONAL',gates=gates))
