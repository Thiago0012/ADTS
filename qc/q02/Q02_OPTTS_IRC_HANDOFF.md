# ADTS R31.4-Q02 | Continuidade OPTTS e IRC

**CONDITIONAL** para inversão de NH₃ HF/STO-3G, singlete, em gás e em SC01 Water-GC2. Usar como controles restritos. A recuperação de estagnação molecular e a precisão global do fluxo ainda não foram demonstradas.

| Origem | Identificador |
|---|---|
| Repositório | Thiago0012/ADTS, research/r314-q02-optts-irc |
| Base Q01 | 53fc3bb84385f4246747a324dc0a28c744c149ff |
| Código científico Q02 | 88262b232d4451abf25b6bba4b324712f6749903 |
| Sessão GeoCore Relay | 168bc7a5-5bb6-4c7e-a03a-e6ebea207348 |
| Versão | 0.27-rc1-r314-q02 |
| Pasta no Git | qc/q02, resultados em results/ |

## Resultados nucleares

Nos cálculos abaixo, cada conexão passou em dois sentidos e dois níveis. A energia na tabela é a da sela. O erro mede distância amostrada bidirecional entre trajetórias, em bohr√u. O RSS indica o maior valor do processo até o job.

| job | E_TS (Eh) | ν imaginária assinada (cm⁻¹) | maior erro | novas E/g | s | RSS KiB |
|---|---:|---:|---:|---:|---:|---:|
| G2/direct | −55,437665310212395 | −1081,376757 | 0,000536241 | 460 | 32,76 | 385404 |
| G2/chain | −55,437665310210875 | −1081,378721 | 0,000541666 | 474 | 36,69 | 385852 |
| G3/direct | −55,44343116656123 | −1227,634615 | 0,000569424 | 445 | 257,89 | 535016 |
| G3/chain | −55,44343116656648 | −1227,637978 | 0,000592233 | 458 | 261,16 | 535016 |

Barreiras eletrônicas dos dois poços nos ramos finos diretos em Eh. Gás 0,01775447728149 e 0,01775447731939. Água 0,02309351853190 e 0,02309351853135. Nenhuma correção termodinâmica. Os 16 extremos são mínimos, altura de N de sinais opostos por par, e equivalentes sob troca de H. Frente a NH3/W da Q01, com ou sem troca H₁↔H₂, o pior desvio de geometria é 4,15·10⁻⁵ bohr√u, de energia 7,16·10⁻¹¹ Eh e de frequência 0,050 cm⁻¹. Nenhum alerta transversal amostrado. O controle analítico bifurcante detectou instabilidade e recusou uma aresta.

No ramo negativo fino gasoso o intervalo 0,663886–0,748601 bohr√u foi comparado ao DOP853 em tempo de fluxo, dt=2 e 1. O refinamento independente diferiu em 1,86·10⁻⁹ bohr√u. O desvio da poligonal foi 1,14·10⁻⁴, abaixo de 0,005, com 71 avaliações adicionais. A referência cobre esse segmento. Na comparação de saída curva, defeitos tangenciais diminuíram nos dois sinais e nos dois kicks. Os maiores erros do gradiente transformado foram 8,53·10⁻⁹ em gás e 4,10·10⁻⁹ em água, em Eh/(bohr√u).

## Controles a preservar

1. Positivos de NH₃. Usar inputs/TS.inp e WT.inp para FREQ e os inputs reais de G2 e G3 para CONNECT ou OPTTS-CONNECT. Os deslocamentos exatos estão em inputs/spec.json. O refinamento gasoso convergiu 6/6 incluindo a confirmação TShold (−0,12 no modo 0 e +0,037 no modo 3). Q01 e Q02 coincidiram nas quatro sementes comuns, 183 avaliações cada. TSmix exigiu 47 em cada e 48 no R22 local com verificação Q01. A cadeia gasosa parte de TSmix e a aquosa de WTplus (+0,04). Conservar ordem N,H,H,H.
2. Negativo histórico. O HF_TS2 de Si(OH)₄ R31.2 tem E≈−583,371129690097 Eh e ||g_R|| reproduzido de 0,00274000716 Eh/bohr. Não iniciar IRC nesse ponto. Em gás, mesmo método e base, 2 threads, bloco 128, trust_radius 0,08, 60 iterações e cota lógica 180 por política local.

| Política HF_TS2 | E/g lógicas | Norma de g_R final (Eh/bohr) | motivo |
|---|---:|---:|---|
| Q01 | 180 | 0,0027823662 | cota |
| Q02 piloto direcional | 124 | 0,0028568990 | iterações |
| Q02 C, completa base | 141 | 0,0026672334 | iterações |
| Q02 D, correção transversal | 180 | 0,0091828102 | cota, quatro cartas |

O piloto gastou menos avaliações e piorou o gradiente. A Q01 gastou 140 avaliações em cinco reconstruções. A variante C mediu 13 direções adicionais após promover oito pares, assimetria 4,21·10⁻⁶ Eh/(bohr² u). A variante D baixou a energia até −583,372150991382 Eh, mas se afastou da estação. Manter D desativada. A próxima investigação de transferência deve testar a orientação química do modo e a parametrização das rotações Si–O–H antes de interpretar mais descidas. Nenhuma identidade de sela foi estabelecida.
3. Recusas. Preservar mínimo como TS, gradiente alto, índice superior, alteração de massa, selo, geometria ou raiz, injeção de classificador, alias, modos ocultos, falha de SCF, lock e orçamento curto. Ler status interno, espectro, evidências e endpoints. A saída de processo sozinha é insuficiente.
4. O conjunto final preserva as decisões de 164 sementes analíticas por método. R22 130 sucessos/5838 E/g, local 134/5562, carteira 150/6782. Persistem falhas no vale curvo. Nos três problemas quadráticos 45D rotacionados, quatro repetições alternadas após aquecimento preservaram hashes da saída científica e baixaram 201 para 196 avaliações por teste. Tempo mediano não melhorou de forma consistente. Em 21D a variante D recuperou dois vales sintéticos e falhou no mais curvo.

## Execução e auditoria

O executor é engine/R12/run_r314.py. Exemplo após extrair o volume G2 em um diretório separado, com o ambiente Python da campanha ativado e ROOT apontando ao checkout. Usar um diretório novo se for necessária nova execução. Não retomar um disco de outro fingerprint.

```bash
mkdir -p novo
cp G2/chain/run.inp novo/nh3.inp
python "$ROOT/engine/R12/run_r314.py" novo/nh3.inp --plan
python "$ROOT/engine/R12/run_r314.py" novo/nh3.inp
```

Para NH₃ usaram-se 2 threads, maxcore 500 MiB por thread, block 256, chol_tol 10⁻¹⁰, GridLebedev, geom_maxiter 80, trust_radius 0,25. Orçamentos G1 90, G2 direto/cadeia 570/535 e G3 550/560. O parser padrão recusa branch_step, branch_displacement, branch_integrator e path_agreement_tol explícitos. Não transcrever o exemplo genérico do roteiro sem conferir o parser. O despacho registra policy.json, inclusive defaults legados. Usa branch_maxiter=400 nos inputs IRC, trap_exp, passo 0,12, kick 0,015, tolerância de caminho 0,005 e sondas a cada 12 passos grossos. A API de baixo nível conserva hybrid como opção histórica. Consultar Q02_METHOD.md para equações e critérios.

Aprovação requer ||g_R||≤10⁻⁵ Eh/bohr, erro rígido ≤10⁻⁷ Eh/(bohr√u), índice e modos resolvidos pelo FREQ Q01. O Session compartilha apenas registros exatos, com a mesma identidade científica. OPTTS-CONNECT pôde rever a sela sem nova E/g. Os extremos custaram 30 novas avaliações cada, com centro já disponível. O estágio de busca antes da FREQ final custou 17 avaliações na cadeia gasosa e 15 na aquosa. Na comparação parcial com Q01, o primeiro ramo grosso de gás caiu de 159 para 68 avaliações de traçado, diferença amostrada 0,000605 bohr√u. O baseline inteiro ficou inconclusivo a 400. Não extrapolar a economia local.

Das 3.427 tentativas nativas em 3.500 permitidas, 3.426 geraram gradiente e uma foi a falha SCF provocada. As 24.554 iterações/Fock de convergência correspondem aos registros completos. G0 431, G1 incluindo R22 506, G2 com referências gasosas 1020, G3 com piloto 918, G4 541 e G5 11. No CSV somar apenas scope=job. Linhas branch excluem custo da FREQ do extremo, logical incluem cache entre políticas e guard são recusas. Em G4 o prefixo repetido economizou 19, 19 e 46 chamadas eletrônicas em B, C e D. Há 6.852 checkpoints verificados, 998 pontos de trajetória inclusive controle parcial, 35 classificações inspecionadas e 12 replays exatos sem nova SCF. Os tempos dos jobs de referência medem a ação com o oráculo criado. Compilação, processos compartilhados e uso de checkpoints limitam comparações.

O arquivo definitivo é results/Q02_RESULTS.csv no Git e Q02_RESULTS_FINAL.csv no Relay. Desconsiderar a prévia Q02_RESULTS.csv do Relay. Q02_AUDIT.json, Q02_GATES.json, Q02_RECOVERY.json e Q02_IRC_COMPARISONS.json dão as verificações e causas. Os sete volumes Q02_G0 até G5 e Q02_ref contêm 8.021 arquivos. Extrair em LAB/raw, conferir Q02_SHA256SUMS.txt a partir dessa pasta. Para auditoria sem SCF, usar uma cópia dos dados, definir LAB e executar evidence.py, tables.py e gates.py a partir do checkout. A versão científica final foi reproduzida por consulta exata de E/g arquivadas com replay.py, que aborta se faltar uma chave. Os diffs intermediários e os fontes dos pilotos em G4 preservam a evolução dos fingerprints. Os nomes P01 em tentativas antigas e no grid referem-se à política local em teste. A ponta documental e a verificação remota ficam no recibo Q02_COMMIT.txt.

Nenhum trabalho de Q03 foi iniciado. Para consumo futuro aceitar apenas evidências nucleares íntegras e conexões com quatro ramos completos. Alertas, casos parciais, falhas de domínio e poços apenas permutados não autorizam ampliar a rede.
