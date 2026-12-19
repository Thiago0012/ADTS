# ADTS R31.5.3 · OPTTS Advanced

**Decisão geral CONDITIONAL.** Uso experimental selecionado com revisão do espectro e do IRC. Preservar Q02 como padrão. A melhoria mais útil foi distinguir limite de validade da carta de uma falha eletrônica. O conjunto reservado não demonstrou ganho geral de recuperação ou economia. A versão não está qualificada para afirmar mecanismos de condensação de silicatos em água.

## Resultados

59 execuções moleculares, incluindo comparações e extensões de orçamento. 3415/3500 avaliações nativas, das quais 58 em SC02. Pico por processo 905880 KiB. As 37 execuções Advanced foram reproduzidas integralmente sem E/g novas sob a interface final. 46 registros somente locais, 2 conexões, 10 censuras de orçamento e 1 inconclusivo. Não são 48 selas distintas. Nenhum falso certificado nos controles negativos executados.

| Ensaio pareado | Q02 | Advanced | E/g lógicas Q02 e Advanced | Discordâncias a favor de Advanced e de Q02 |
|---|---:|---:|---:|---:|
| Reserva analítica | 33/64 | 33/64 | 1517 e 2256 | 0 e 0 |
| Transferência analítica Q02.1 | 2/12 | 2/12 | 2329 e 1386 | 0 e 0 |
| Históricos moleculares | 6/6 | 6/6 | 166 e 166 | 0 e 0 |
| Perturbações no gás, 64 | 1/7 | 7/7 | 410 e 308 | 6 e 0 |
| Sensibilidade, 96 | 6/7 | 7/7 | 362 e 308 | 1 e 0 |
| Controle retrospectivo sem reserva, 64 | 6/7 | 7/7 | 330 e 308 | 1 e 0 |
| Suplemento SC01, 64 | 0/2 | 2/2 | 128 e 101 | 2 e 0 |

Nos sete casos primários, IC Wilson 95% de 64,6–100% para 7/7 e 2,6–51,3% para 1/7. A 96, 6/7 corresponde a 48,7–97,4%. O custo por sucesso de 44 contra 55 no controle sem reserva inclui o trabalho censurado. Os seis sucessos comuns desse controle custaram 264 contra 266. Assim, o ganho agregado de 20% depende da recuperação de uma única torção. Não extrapolar. No conjunto de seis controles e sete perturbações, maior erro de energia Advanced de 4,11×10⁻¹¹ Eh ou menos, distância MW ≤4,40×10⁻⁵, overlap >0,99999 e maior desvio de frequência de 0,042 cm⁻¹ ou menos.

| Resultado molecular | Modo imaginário em cm⁻¹ | Evidência nesta campanha |
|---|---:|---|
| NH₃, mínimo inicial | 1081,37i | Conexão, inversão, barreira 11,1411 kcal/mol |
| H₂O₂, rota longa cis | 685,02i | Alvo R/P confirmado, barreira 9,1396 kcal/mol |
| H₂O₂, rota curta trans | 48,09i | Sela local também recuperada pelo controle cartesiano |
| HCN deslocado, metas C–H/N–H | 1248,64i | Sela local em 31 avaliações |
| SN2 cloreto, troca de carta | 562,06i | Sela local, C–Cl de 2,188708 Å e derivadas opostas |
| AlOH | 1631,40i | Somente local |
| Si(OH)₄ gás | 183,14i | 21 modos, 89 avaliações, gradiente 7,35×10⁻⁸ Eh/bohr |
| SiH₂O SC01 | 2106,30i | Somente local, veto transversal histórico mantido |
| H₂O₂ trans e cis SC02 | 147,62i e 589,64i | Duas selas locais, 29 avaliações por caso |

As duas conexões passaram por quatro descidas BDF2 cada. Os desvios máximos entre caminhos foram 0,0005953 e 0,0004068 bohr√u. A comparação com os extremos mapeados da NH₃ foi posterior à busca. A cis já tinha o produto como entrada. As metas incorretas foram rejeitadas. Os dois caminhos torsionais ligam conformações, sem evidência de duas condensações. Em Si(OH)₄ aquoso o modelo parcial errou a tendência do gradiente. Os planos Si–O–Al estão fora do domínio SC01. Ver LIMITATIONS.md.

## Execução e rastreabilidade

Base SOLV 05a73a57496baa67077cd266d1b7715c10585c57, descendente de CORE b1afd76f5016759c9e23fa39ceac013d590e3e73. Branch research/r3153-optts-advanced. O arquivo externo COMMIT.txt identifica a revisão e remote.txt registra a leitura remota. O bundle é incremental sobre SOLV. ADTS-R3153.tar.gz contém o código rastreado completo. O motor, HESS/FREQ, SC01/02 e o integrador não foram modificados.

Com ambiente nativo da R31.5 disponível, a partir da raiz e com pasta de saída nova

```bash
./adts-r315 qc/r3153/inputs/G4_NH3/job.inp --advanced qc/r3153/inputs/G4_NH3/spec.json --out tentativa
./adts-r315 qc/r3153/inputs/G5_long/job.inp --advanced qc/r3153/inputs/G5_long/spec.json --out rota_cis
```

O segundo exemplo inclui IRC e pode ser caro. Para reprodução sem cálculos, extraia R3153_evidence.zip em diretório vazio e confira SHA256SUMS.txt a partir dele. Defina FAST para esse diretório e LAB para uma pasta de trabalho existente. No checkout publicado com o Python e bibliotecas do ADTS, use OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1, MKL_NUM_THREADS=1 e NUMBA_NUM_THREADS=2. Execute python qc/r3153/final_check.py. O script utiliza --replay-only. Para reconstruir tabelas em cópia gravável, execute audit.py, stencils.py e gates.py na mesma pasta de scripts. reference_data contém recortes históricos e hashes dos originais. fixtures.py e transfer.py são de coleta na máquina original, dispensáveis na reprodução. As políticas e arquivos efetivos acompanham cada tentativa.

METHOD.md descreve as equações. RECHART.md e SN2_140.json documentam a intervenção posterior. RESULTS.csv detalha classificações, COST.csv e STENCILS.csv discriminam custos, RECOVERY.jsonl e CANDIDATES.jsonl registram ações. ABLATION.csv, PAIRED.json, WATER_EXTRA e ALLOCATION.csv distinguem as amostras. IRC.csv e PROFILE.csv trazem as trajetórias validadas. O diretório raw inclui checkpoints, logs, geometrias XYZ, Hessianas, frequências e resultados negativos. O arquivo de especificação é somente referência histórica. Os scripts e documentos no commit prevalecem sobre cópias intermediárias do Relay. Próxima decisão científica recomendada em campanha autorizada separada é avaliar a troca de carta prospectivamente e resolver o erro de curvatura em água. R31.5.4 não iniciada.

## Prioridade definida pelo pesquisador

Qualificar primeiro o ADTS em solução aquosa com SC02. A fase gasosa permanece como controle de regressão matemática e eletrônica. Para Si–O–Al e demais composições incompatíveis com SC01, priorizar SC02 dentro do domínio e do orçamento autorizados. As dez avaliações de Si(OH)₄ em água com SC01 foram insuficientes para determinar se o OPTTS Advanced recupera a estagnação. Ver [diretriz de continuidade](PRIORIDADES.md). A R31.5.4 permanece suspensa até nova especificação científica.
