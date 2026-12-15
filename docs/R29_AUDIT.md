# R29-AUDIT — qualificação incremental sobre R28/0.40
15 dezembro 2026. O executável de cálculo continua R28; OPTTS não alterado. R29 identifica a camada de auditoria, não uma nova release de produção.

## Referências e decisões
- https://sites.google.com/site/orcainputlibrary/dft-calculations : recomenda controle de erro das aproximações RI, dispersão e benchmarking. Não impõe a arquitetura ORCA.
- https://www.faccts.de/docs/orca/7.0/manual/contents/modelchemistries/DensityFunctionalTheory.html : separação de alcance da troca, híbridos globais e de longo alcance; LC-LDAx/PBEc ADTS não é wB97X-D3.
- https://orca-manual.mpi-muelheim.mpg.de/contents/modelchemistries/dispersioncorrections.html : D3(0) e D3(BJ) são parametrizações distintas; ATM explícito. Não usar D2 como fallback.
- https://mattermodeling.stackexchange.com/questions/11460/which-is-better-for-binding-energies-dft-d3-or-ri-mp2 : discussão técnica, não benchmark primário. Não adicionar MP2.

## Alterações
- `R12/audit_r29.py`: avaliação direcional com pivôs comuns da Cholesky completa, âncora mais estrita, dois h, transporte orbital a partir da geometria central, log SCF e gravação incremental atômica JSON. Modo angular com duas rotações fixas, norma vetorial máxima por átomo, decomposição dos erros. Não altera a PES. `./adts audit input.inp --mode fd --output fd.json` ou `--mode rotation`.
- `R12/qualify_r29.py`: quatro grades; comparação em todas as orientações, referência 120x2030 não candidata; ao menos duas rotações; nenhuma alteração durante a trajetória. `./adts qualify input.inp --output qualify.json`. A cavidade permanece fixa. O modo padrão inclui deslocamento adicional; o teste H2 executado usou `--displacements 0`. 5 testes sintéticos de contrato passaram.
- Protótipo LC: `lr_cholesky_r29.py`, `engine_r29_lc.py`, `gradient_r29_lc.py` com âncora LR independente e validação do resíduo em cada geometria. Teste H2 real em `research/stage5/test_lc_anchor_r29.py`; não integrado ao driver padrão e não libera OPTTS LC. Limite 40 AOs mantido.
- `adts-r28` preserva launcher anterior; `adts` acrescenta audit e novo qualify, demais tarefas continuam R28 (0.40). Não alteramos arquivos Python históricos.

## Testes moleculares
- Água PBE0/STO-3G, Lebedev 100/1454, duas rotações: GC2-590 reprovou (1.1002943e-5, 1.4527490e-5 Eh/bohr); GC2-974 passou (7.6229459e-6, 4.1404751e-6). Norma vetorial por átomo, não componente cartesiana. Erro máximo reduziu 47,5%; ambas cavidades usam a mesma formulação, mas discretizações diferentes. Não muda default. Não qualifica ânions, outras geometrias nem hidratação física.
- OH UPBE0/6-31+G(d,p)-6d, 0.98 angstrom, Lebedev 75/590: tentativa a frio abortada por timeout 240s após âncora, centro e um deslocamento (113.449 s); nova bateria com transporte orbital e pivôs comuns completou 6 avaliações. E=-75.65705699620352 Eh, S2=0.752516902; erros direcionais 8.5031140e-7 e 2.1242877e-7 Eh/bohr. Deslocamentos 5.673/4.211/4.074/4.806 s, 2 ciclos no centro transportado vs 14 no anchor a frio. Ganho amostral, concorrência variável; não generalizar. Ocupações transportadas concordam localmente; não prova global da raiz.
- H2 PBE0/STO-3G: novo qualify via CLI, 12 E/g (4 grades x 3 orientações), selecionou 50x302, erro angular 2.2891e-8, diferença de gradiente 1.4232e-7 Eh/bohr frente 120x2030. Uma geometria apenas.
- LC H2: ver `evidence_r29/lc_anchor.json`; ambas as sequências de pivôs mantidas, teste direcional em dois passos. Nenhuma ativação de trajetória LC.
- `mathtest` e `networktest`: exit 0. D3 preflight exit 2: biblioteca ausente. Tentativa pip sem distribuição disponível; download direto da wheel oficial também falhou. Não há teste químico D3. Para preparar ambiente Linux Python 3.13: instalar `dftd3==1.3.2` em ambiente de teste, verificar hashes oficiais e licenças, rodar auditorias E/g com `dispersion d3zero` ou `d3bj` em `%method` e comparar diferenças finitas. A instalação não equivale à qualificação.

## Pendências
A Rota C completa PBE0/233 AOs/GC2 não foi executada. Ambiente ~5.8 GiB RAM, 5 CPUs; avaliação HF mínima R28 já custou 100 s (97 s Cholesky e gradiente bielectrônico). Não alegamos ganho integral ou remoção de gargalo. Priorizar otimização comprovada de integrais e adjunto em benchmark controlado; não relaxar tolerâncias para aparentar desempenho. Validação externa, IRC rigoroso, D3, LC para trajetórias, AE geral e solvatação em silicatos pendentes. BFE/APR congelados. Manual atualizado separadamente como edição histórica R22 + capítulo 11 e addendum de roadmap; não é certificado de produção.
