# R31.5 · relatório de qualificação selecionada

**CORE aprovado no conjunto testado. SC02-G utilizável como pesquisa em domínio não linear, sem promoção a padrão universal.** O motor eletrônico é o ADTS. Nenhuma etapa posterior à SOLV foi iniciada. As evidências da sessão GeoCore Relay aa8821b0-b40a-462d-bb90-e694f9ea39db incluem controles negativos.

## Resultados principais

* [CORE](CORE.md) — EVD e EV recuperaram os dois pontos recusados pelo EVR, com tolerâncias originais e sem troca automática de algoritmo. Concordância em 63 pares de drivers e seis caminhos integrados. A estabilidade local eletrônica foi testada apenas em sistemas selecionados.
* [SC02-G](SOLV.md) — o atlas amplia a cobertura geométrica sem alterar a SC01. Nove controles geométricos sintéticos passaram nas transformações de E, g e H. Em três moléculas (H₂O, NH₃ e H₂O₂ trans), cada uma com 20 rotações, permutações, translações e reflexão, os máximos nativos foram 1,71e−13 Eh e 4,29e−12 Eh/bohr. O maior erro direcional de FD no menor passo foi 2,10e−8 Eh/bohr. A Hessiana nuclear Q01 foi comparada na água reotimizada em duas transformações adicionais, com erro espectral até 4,32e−6 Eh/bohr² e diferença de frequência até 0,00537 cm⁻¹. A cobertura de Hessianas moleculares é menor que a sintética.
* [Matriz aquosa](results/SOLV_MATRIX.csv) — 19 respostas E/g com dimensão conferida. Maior torque 4,65e−10 Eh e força residual 2,78e−11 Eh/bohr. As quatro geometrias lineares foram recusadas e as versões fletidas a 0,5 bohr admitiram E/g. As sondas axiais mostram aliasing de harmônicos. Nenhum mínimo linear foi certificado.
* [Espectros](results/SOLV_SPECTRA.csv) — Q01 completo na malha de 350, água com índice zero, NH₃, H₂O₂ cis e trans com índice um. A malha de 590 confirmou os dois índices do peróxido, em novas geometrias e sem vínculo automático com mínimos. Em ambos os casos o movimento imaginário altera a torção H–O–O–H em sentidos opostos. A validação por deslocamentos locais não substitui IRC.

|H₂O₂|350, cm⁻¹|590, cm⁻¹|norma g a 590, Eh/bohr|E a 590, Eh|
|---|---:|---:|---:|---:|
|trans|−148,25394|−147,61876|1,14e−9|−148,774925957600|
|cis|−588,95133|−589,64272|1,06e−8|−148,767501190821|

A diferença de aproximadamente 0,64–0,69 cm⁻¹ entre malhas não é equivalência espectral de alta precisão. O critério de 0,05 cm⁻¹ do CORE compara drivers na mesma PES. Entre 590 e 974 em geometria fixa, trans apresentou |ΔE| de 1,34e−8 Eh e ||Δg|| de 3,03e−7 Eh/bohr, cis apresentou 9,44e−11 Eh e 4,49e−7 Eh/bohr. É importante monitorar gradientes mesmo quando a energia pouco muda. Não há demonstração de convergência uniforme. Os números completos prevalecem sobre os arredondamentos.

## Transferência para silicatos e aluminatos

|Controle de 350 nós|E em Eh|Ciclos|Tempo E/g em s|
|---|---:|---:|---:|
|Si(OH)₄|−583,3994559167445|19|84,92|
|Si–O–Al neutro|−1045,7257994912306|24|129,99|
|Si–O–Al aniônico|−1120,116016380662|23|178,72|
|Si–O–Si|−1166,6037265064251|25|177,65|

Amostras de composição e carga distintas, não subtrair essas energias para construir barreiras. Pico cumulativo do processo de 1525648 KiB. As oito tentativas de planejamento em 590/974 excederam o orçamento do atlas. Sem Hessianas, conectividade ou calibração física demonstradas para essas pontes.

## Decisão sobre resposta e custo

Cholesky permanece no perfil denso. Em 12 RHS de três sistemas, blocos atômicos demandaram 20–29 iterações e Jacobi 28–36. O custo de montar e aplicar os blocos superou a economia de iterações. O lote com fatoração já disponível foi mais rápido nesses testes. O piloto denso não mede o benefício de uma futura implementação matricial implícita. Maior diferença observada do Fock em derivada da densidade ≤1,15e−12 e de gradiente explícito direcional ≤3,12e−12. Sem conclusão de aceleração geral.

Em resultados aquosos, considerar somente as séries corrigidas S2v2 dos cinco sistemas pequenos, os arquivos continued_Q01 para H₂O e trans a 350, e os certificados completos de 590. As tentativas inválidas originais e os alertas de BFGS permanecem arquivados. Consulte [os gates](results/SOLV_GATES.json) para a contagem final. Os custos incluem aquecimento, execução concorrente e interrupção entre etapas. O relógio de tempo ativo dos cálculos exclui o período sem processos.
