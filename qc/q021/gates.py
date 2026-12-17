"""Mechanical qualification checks and decision. Run after the final audit."""
from common import *
r=read(out/'Q021_RECOVERY.json')
gates={}
def gate(name,status,value,limit,unit,reference,evidence,reason):
    gates[name]=dict(status=status,value=value,limit=limit,unit=unit,reference=reference,evidence=evidence,reason=reason)

g=read(raw/'G0/integrity.json')
assert g['replay.inp']<1.e-14 and g['delta_g']<1e-6 and g['delta_E']<1e-7
assert r['total_attempts']<=1200
gate('G0','PASS',r['total_attempts'],1200,'novas tentativas E/g','Q02 e HF_TS2 original','G0/integrity.json',
    'Integridade e orçamento verificados. Usada a geometria original exata da Q02.')
t=read(raw/'G1/algebra.json')
kkt=max(ti['kkt'] for ti in t['trust'])
fd=max(max(a['fd']) for a in t['geometry'].values())
assert kkt<=1e-10 and fd<=1e-6
gate('G1a','PASS',[kkt,fd],[1e-10,1e-6],'resíduo KKT e erro relativo de J','SLSQP, math_checks e FD','G1/algebra.json','TR, Wilson, Schur e controles de perfil verificados.')
grid=read(raw/'G1/grid_benchmark.json')['rows']
scores=[sum(s[k]['success'] for s in grid) for k in ('P01','R22','portfolio')]
assert scores==[134,130,150] and len(grid)==164
for b,s in zip(read(old/'G5/economy/grid_benchmark.json')['rows'],grid,strict=True):
    for k in ('P01','R22','portfolio'):
        assert b['seed']==s['seed'] and b['surface']==s['surface']
        assert (b[k]['calls'],b[k]['success'])==(s[k]['calls'],s[k]['success'])
hold=read(raw/'G1/ablation_3140299.json')
ok={k:{t['case'] for t in hold if t['approved'] and t['policy']==k} for k in ['Q02','A','AB','ABC']}
assert ok['Q02']<ok['AB'] and all(not t['approved'] or t['distance']<.001 for t in hold)
gate('G1b','PASS',dict(grid=scores,reserved={k:len(u) for k,u in ok.items()}),'zero regressões nos 164 controles, ganho nas 12 reservadas','êxitos','Q02 congelada','G1/grid_benchmark.json, G1/ablation_3140299.json','Carteira preservada. AB melhora o conjunto sintético. ABC não amplia êxitos.')
nh=read(raw/'G1/nh3.json')
assert len(nh)==7 and all(q['passed'] and q['max_dcm']<.1 and q['mode_overlap']>=.99 for q in nh.values())
gate('G1c','PASS',len(nh),7,'replays exatos','NH3 gás e SC01','G1/nh3.json','Sem nova avaliação eletrônica. Controle do caminho preservado.')
c=read(raw/'G2/Q021_SN2_FREQUENCY.json')['certificate']
assert spectrum_ok(c) and c['index']==1 and c['dimension']==12
for keyname in ('near_Q02','near_AB','hold_Q02','hold_AB'):
    s=read(raw/f'G2/{keyname}/data.json')
    assert s['target'] and s['pid']==c['protocol'] and spectrum_ok(s['certificate'])
    assert s['certificate']['gradient_norm']<=1e-5 and np.prod(s['chemical']['dr'])<0
gate('G2/Cl','INCONCLUSIVE',read(raw/'G2/Cl_depth3.json')['audits'][-1]['energy_curvature_error'],
     'indicador + arredondamento','Eh/(bohr² u)','Cholesky 1e-8','G2/Cl_depth3.json','Divergência energia/gradiente. Cota de 85 atingida.')
gate('G2/ClT','PASS',dict(gR=c['gradient_norm'],index=c['index'],matches=4),dict(gR=1e-5,index=1,matches=4),'Eh/bohr, índice e identidades','ClT 1e-10','G2/Q021_SN2_FREQUENCY.json e G2/*/data.json','Sela local e modo de troca confirmados, custos lógicos empatados.')
s=read(raw/'G3/probe/data.json')
assert s['consistent'] and s['reproduction']['dE']==0 and s['reproduction']['dg']==0
gate('G3a','PASS',[0.,0.],[1e-7,1e-6],'Eh, Eh/bohr','Q02c','G3/diagnosis.json e G3/probe/data.json','Centro reavaliado e pares reconstruídos, sem importar o certificado.')
x=read(raw/'G3/C/data.json');y=read(raw/'G3/refresh.json')
assert not x['success'] and 1e-5<x['best'][0]<2.74e-4 and y['w'][1]<0
assert all(v['rayleigh']<0 and v['scalar']<0 for v in read(raw/'G3/soft/data.json')['probes'])
gate('G3b','INCONCLUSIVE',x['best'][0],1e-5,'Eh/bohr','HF_TS2','G3/C/data.json, G3/refresh.json, G3/soft/data.json','Meta intermediária atingida. Estação não alcançada, segunda direção negativa. Reinício recusado.')
q=read(raw/'G4/Q021_IRC_AUDIT.json')
assert not q['edges'] and q['status']=='budget_exhausted' and q['pilot_linear_estimate']>550
gate('G4','INCONCLUSIVE',len(q['edges']),1,'conexões verificadas','Q02 trap_exp, 4 extremos','G4/Q021_IRC_AUDIT.json','Piloto parcial. Projeção ultrapassa a verba. Sem aprovação do mecanismo.')
assert not (raw/'G5/engine.diff').read_bytes()
assert all('OK' in (raw/f'G5/{k}.log').read_text() for k in ('qc','Q01','Q02','recovery'))
assert (raw/'G5/frozen.log').read_text().count('OK')==6
gate('G5','PASS',0,0,'arquivos científicos congelados modificados','0b92bdb','G5/engine.diff, G5/frozen.log e logs de testes','Sem substituição do caminho padrão. Hashes de distribuição no manifesto.')
save_json(out/'Q021_GATES.json',dict(decision='CONDITIONAL',default='Q02',mechanism_promoted=False,gates=gates))
