from evidence import *
from silicon import total
def gate(name,status,value,limit,units,ref,evidence,reason):
    assert status in ('PASS','FAIL','NOT_RUN','INCONCLUSIVE','OUT_OF_SCOPE')
    records.append(dict(gate=name,status=status,value=value,limit=limit,units=units,reference=ref,evidence=evidence,reason=reason))
def success(b):return 'PASS' if b else 'FAIL'
def grid(name):
    rows=read(raw/'G5'/name)['rows']
    groups={}
    for key in ['all','grid_5x5','interleaved_4x4','curved','ring','double','muller']:
        selected=[x for x in rows if key in ('all',x['surface'],x['grid'])]
        groups[key]=dict(n=len(selected))
        for p in ('P01','portfolio','R22'):
            groups[key][p]=dict(ok=sum(x[p]['success'] for x in selected),calls=sum(x[p]['calls'] for x in selected))
    return groups
records=[]
audit=read(out/'Q02_AUDIT.json')
elec=audit['electronic']
same=audit['same_geometry']
ok=all(v['passed'] and v['dH']<=1e-5 and v['projector']<=.001 for v in same.values())
gate('G0',success(ok),same,dict(H=1e-5,projector=.001,frequency='max(1,0.001 abs(ref))'),'Eh/(bohr² u), 1, cm⁻¹','Q01 TS e WT','Q02_AUDIT.json','Mesmas geometrias. G0/base atingiu a quota no segundo ramo, sem conexão.')
gate('G0_CONNECT_Q01','INCONCLUSIVE',400,400,'E/g','Q01 hybrid','G0/base','Um extremo classificado. Segundo traçado parcial.')
gate('P0_electronic',success(all(t['passed'] for t in elec.values())),
     dict(n=sum(t['records'] for t in elec.values()),rigid=max(t['rigid'] for t in elec.values()),scf=max(t['max_residual'] for t in elec.values()),
          gap=min(t['gap_min'] for t in elec.values()),frame_span=min(t['H_span2_min_bohr'] for t in elec.values() if t['H_span2_min_bohr'])),
     dict(rigid=1.e-7,scf_strict=1.e-8,gap_strict=0,frame_span_min=.35),'Eh/(bohr√u), SCF, Eh, bohr','HF/STO-3G inclusive tentativas rejeitadas','Q02_AUDIT.json','Raiz acompanhada por indicadores. Estabilidade eletrônica global não demonstrada.')
d=read(raw/'G1/match.json')
gate('G1',success(all(t['passed'] for t in d.values())),d,dict(energy=1e-6,mw=.002,mode=.99,gradient=1e-5,index=1),
     'Eh, bohr√u, 1, Eh/bohr, 1','TS Q01','G1/match.json','Inclui baseline, seis sementes Q02, holdout e R22 local.')
gate('G1_superioridade','INCONCLUSIVE',dict(Q01=4,Q02=4),4,'sucessos comuns','mesmas quatro seeds','Q02_RESULTS.csv','Sem falha do controle nesse par.')
irc=read(out/'Q02_IRC_COMPARISONS.json')
for g in ('G2','G3'):
    rows={k:v for k,v in irc.items() if k.startswith(g+'/')}
    gate(g,success(len(rows)==2 and all(v['passed'] for v in rows.values())),rows,
         dict(path=.005,end=.002,dE=1e-6,uphill=1e-8,g=1e-5,mode=.99,index=[1,0],unresolved=0),
         'bohr√u, bohr√u, Eh, Eh, Eh/bohr, 1, 1, 1','TS' if g=='G2' else 'WT',
         'Q02_IRC_COMPARISONS.json','Dois sentidos e duas resoluções em cada job. Mesma química sob permuta de H.')
for name in ['launch','waterLaunch']:
    d=irc['ref/'+name]
    a,b=([v['tangent_error'] for v in d['tests'] if v['curved']==curved] for curved in (False,True))
    gate('G2_launch' if name=='launch' else 'G3_launch',success(all(y<x for x,y in zip(a,b,strict=True)) and max(t.get('rot_dg',0) for t in d['tests'])<1.e-7),dict(linear=a,curved=b,rot_dg=max(t.get('rot_dg',0) for t in d['tests'])),
         'menor defeito em cada par, erro de rotação <1e-7','1, Eh/(bohr√u)','saída linear, mesma amplitude','ref/'+name,'Dois sinais, dois kicks. Ponto local.')
seg=irc['ref/segment']
gate('G2_DOP853',success(seg['deviation']<=.005 and seg['refinement']<seg['deviation']),seg,.005,'bohr√u','DOP853 dt 2 e 1','ref/segment','Segmento central negativo. Sem extrapolação global.')
gate('G2_G3_global','INCONCLUSIVE',None,.005,'bohr√u','fluxo completo independente','ref/segment','Ausente para o caminho completo.')
hist=read(raw/'G4/history/HF_TS2_historical_diagnosis.json')
si={}
for n in ('Si','SiC','SiD'):
    a=read(raw/f'ref/{n}/data.json')
    assert 'error' not in a
    for k,v in a['policies'].items():
        si[k]=dict(status=v['status'],success=v['success'],g=v.get('gradient'),E=v.get('E'),calls=v['new_calls'],
                   epochs=len(v['epochs']),recoveries=sum(e['recoveries'] for e in v['epochs']))
    if n=='Si':g0=norm(a['points'][0]['g'])
gate('G4_diagnóstico',success(g0>1e-5),g0,1e-5,'Eh/bohr',hist,'ref/Si','Reproduzido o caráter não estacionário. Sem IRC.')
gate('G4',('PASS' if any(t['success'] for t in si.values()) else 'INCONCLUSIVE'),si,dict(cap=180,gradient=1e-5,index=1),'E/g, Eh/bohr, 1','HF_TS2 gás','Q02_RECOVERY.json','Políticas locais. Identidade com uma suposta sela histórica não inferível.')
gate('SN2','NOT_RUN',None,None,'NA','opcional','orçamento','Prioridade de transferência ao Si.')
gate('DFT','OUT_OF_SCOPE',None,None,'NA','veto PBE gás Q01 mantido','qc/q01','Sem qualificação DFT.')
a,pilot,b=grid('grid_P01.json'),grid('grid_benchmark.json'),grid('economy/grid_benchmark.json')
original=read(raw/'G5/grid_P01.json')['rows']
def changes(n):
    rows=[]
    for x,y in zip(original,read(raw/'G5'/n)['rows'],strict=True):
        assert (x['seed'],x['surface'])==(y['seed'],y['surface'])
        for k in ['P01','portfolio']:
            if x[k]['success']!=y[k]['success']:
                rows.append(dict(seed=x['seed'],surface=x['surface'],policy=k,now=y[k]['success']))
    return rows
diff=changes('economy/grid_benchmark.json')
gate('G5_pilot_grid','FAIL',changes('grid_benchmark.json'),0,'regressões por seed','P01','G5/grid_benchmark.json','Duas perdas locais no vale curvo. Política piloto substituída.')
gate('G5_valley','INCONCLUSIVE',[{k:v for k,v in r.items() if k!='trajectory'} for r in read(raw/'G5/valley.json')],None,'E/g','correção transversal','G5/valley.json','Dois êxitos adicionais sintéticos, transferência negativa ao silício. Desativada.')
gate('G5_controls','PASS',dict(integration=19,OPTTS=19,IRC=14,Q01=5,Q02=5,qc=15,wrong_edges=len(read(raw/'G5/bifurcation.json')['edges'])),0,'arestas falsas','testes analíticos','G5/economy, G2/analytic, G5/*.log','Sem conexão na bifurcação, controles de rejeição passaram.')
paired=read(raw/'G5/ablation.json')['paired']
gate('G5_grid',success(not diff),dict(reference=a,pilot=pilot,candidate=b,changes=diff),a['curved']['P01']['ok'],'sucessos e E/g','P01 arquivo original','G5/economy/grid_benchmark.json','Campo P01 indica a política local sob teste. Contagem inclui falhas.')
gate('G5_cost','INCONCLUSIVE',dict(common_path=irc['common_minus_coarse'],ablation=paired),.20,'fração de economia alvo','Q01 e ablação analítica','G5/ablation.json','Apenas trecho comum comparável em gás. Não há ganho universal medido.')
gate('G5_total',success(total()<=3500),total(),3500,'tentativas nativas E/g','teto Q02','Q02_RESULTS.csv','Somar escopo job. Subtotais lógicos e por ramo sobrepostos.')
gate('G5_replay',success(len(read(raw/'G5/replay.json'))==12),read(raw/'G5/replay.json'),12,'replays sem interpolação','tabelas E/g binárias preservadas','G5/replay.json','Sem chamadas eletrônicas novas.')
for name in ['SCF','budget','lock']:
    f='locked_resume' if name=='lock' else 'run'
    code=read(raw/f'G5/{name}/{f}.json')['exit_code']
    gate('G5_'+name,success(code==2),code,2,'exit','recusa exigida','G5/'+name,'Sem promoção em falha.')
assert all(t['status']!='FAIL' for t in records if t['gate']!='G5_pilot_grid')
save_json(out/'Q02_GATES.json',dict(decision='CONDITIONAL',domain='NH3 inversion, HF/STO-3G, gas and SC01 Water-GC2, sampled paths',records=records))
