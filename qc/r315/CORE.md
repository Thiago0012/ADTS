# R31.5.1 · diagnóstico de ortogonalização

Pesquisa sobre IM01-W e IM01, sem mudança de padrão geral. O lançador `./adts-r315 INPUT --out DEST [--overlap-driver evd|ev|evr]` especifica um único driver para a métrica durante toda a avaliação, inclusive durante Hessiana e IRC. A opção experimental omite a troca automática do protótipo algébrico para evitar misturar respostas. O caminho legado de `adts-im01` foi mantido. Use o histórico correspondente para ler checkpoints antigos. O hash do protocolo inclui fontes e configuração, inclusive o driver.

## Equações e limites

S = U diag(s) Uᵀ e X = U diag(1/√s) Uᵀ. Diagonalizar XᵀFX, C = XC′, Pσ = Cocc,σ Cocc,σᵀ. O solver do Fock permanece igual. Recusar s mínimo < 1e−8 ou ≤ 1e−10 s máximo e ||XᵀSX−I||₂ > 1e−10. Sem redução de posto. Espectro e posto disponível no diagnóstico. Uma recusa invalida o stencil. Preservar a distinção entre o posto da sobreposição e o da decomposição das ERIs. Comparar Tr(PS), PσSPσ−Pσ, CᵀSC−I e FC−SCε. Para P total restrita comparar PSP−2P.

O critério nativo de resíduo é a norma Frobenius empilhada dos dois Xᵀ(FσPσS−SPσFσ)X. A norma do comutador da densidade total restrita é √2 vezes esse número. As duas são registradas. TightSCF exige simultaneamente resíduo < 1e−11 e |ΔE| < 1e−10 Eh. Os inputs integrados sem TightSCF preservam o controle efetivo original. A indicação da tolerância no relatório R31.5 corresponde ao valor usado pelo solver. O teste de métrica isolado não prediz convergência.

## Resultados

* **Pontos aquosos da IM01-W**. Reutilizamos somente coordenadas no referencial original, protocolo SC01/590 com ε = 78,4 e HF/STO-3G. Para a partida quente os orbitais foram recalculados por driver na geometria anterior mais próxima disponível, sem compor caches. Distâncias máximas de 3,05e−5 e 0,08087 bohr. EVR esgotou 160 ciclos nas duas partidas de H₂O₂ e de SiH₂O. A frio, resíduos de 1,21626e−11 e 1,49838e−11. EVD e EV fecharam em 18/11 e 22/18 ciclos, respectivamente a frio e a quente. As energias frias EVD foram −148,77616630818932 e −360,55705364465445 Eh. Energias finais das recusas não são respostas convergidas. Ver CORE_SCF.csv e CORE_FIXED.json.
* **Matriz**. 15 geometrias HF/STO-3G com três drivers, mais PBE e PBE0/STO-3G e HF/6-31+G(d,p) cartesiana para H₂O e NH₃. Em CORE_MATRIX.csv, o sufixo hf distingue a base ampliada. Os 63 pares independentes de escolha de driver nos 21 controles passaram. Máximos de 1,82e−12 Eh, 2,57e−12 Eh/bohr e 1,87e−11 para ΔE, ||Δg|| e ||ΔPσ|| empilhada. Maior κ(S) de 324,42 e erro métrico de 2,96e−13 ou inferior. Incluídos Si–O–Si, Si–O–Al neutro e aniônico, Si(OH)₄ e SN2. A estabilidade local foi testada e aceita somente no espaço sondado em H₂, H₂O e NH₃ HF/STO-3G. Os demais controles não estabelecem estabilidade eletrônica.
* **Diferenças finitas**. CORE_FD.json contém 9 componentes da água HF e duas direções por controle restante, três passos, mesma configuração por série. Na fase aquosa a verificação local dos dois pontos é feita no referencial fixo das integrais. Os máximos a 0,00075 bohr foram 8,49e−8 (água HF), 2,00e−8 (água PBE), 1,89e−8 (NH₃ PBE0), 6,79e−8 (cis aquoso), 2,12e−8 (SiH₂O aquoso) e 7,31e−9 (SN2), em Eh/bohr. A queda aproximadamente quadrática é compatível com diferenças centrais. O espaçamento de máquina dividido por h é uma escala de arredondamento, não o erro eletrônico total. Entre drivers, dispersões de energia até 1,82e−12 Eh indicam sensibilidade numérica acima de um único ULP.
* **Custo**. Três repetições intercaladas de NH₃, após aquecimento, sob carga concorrente. Mediana ± MAD em ms para diagonalização de S, SCF desde a entrada e E/g total. EVD 0,081 ± 0,001 / 20,76 ± 1,81 / 75,19 ± 8,40. EVR 0,092 ± 0,026 / 18,83 ± 0,02 / 74,91 ± 1,12. EV 0,071 ± 0,004 / 22,42 ± 3,77 / 72,28 ± 28,28. Pico cumulativo do processo 537304 KiB, inclui compilação e casos anteriores. A cota foi de duas CPUs. A fila de pontos e os dois integrados se sobrepuseram parcialmente com três processos de uma thread, acima da concorrência planejada. Não inferir aceleração. O ganho demonstrado é recuperar falhas. Um controle de duas threads de Numba versus uma reproduziu E, g e P.
* **Retomada**. NH₃ com 450 registros importados, zero E/g novos. Recusa com EVR na mesma origem. O primeiro teste de saída falhou por imprimir a contagem lógica. Corrigido somente no lançador R31.5 e testado novamente, sem mudar o cálculo. Controle de permutação AO, degenerescência e cruzamento de posto em test_core.py. O veto transversal SiH₂O e o índice um de Si(OH)₄ no gás sem IRC são reauditorias documentais e numéricas dos originais, sem nova classificação EVD.

## Reprodução

Executar no commit CORE com o ambiente do motor IM01-W. Definir ROOT como raiz do checkout, LAB como pasta de trabalho, FAST como scratch vazio. Definir OMP_NUM_THREADS, OPENBLAS_NUM_THREADS e MKL_NUM_THREADS iguais a 1, NUMBA_NUM_THREADS=2. Logs do ambiente em control/tests.log. A referência está em reference com hashes de origem. O anexo anterior de Water não integra esta campanha.

```bash
(cd qc/r315/reference && python test_reference.py)
python qc/r315/test_core.py
python qc/im01/test_input.py
bash qc/r315/suite.sh NH3 HCN peroxide water cis
bash qc/r315/restart.sh
python qc/r315/points.py reject bench matrix
python qc/r315/fd.py
python qc/r315/analyze.py
python qc/r315/check_paths.py
```

Para reauditoria histórica, IM01_RAW e W_RAW designam as raízes de evidência IM01 e IM01-W. Os hashes das referências e arquivos originais desta campanha são preservados separadamente. Os estágios nativos usam as rotinas ADTS, sem motor externo. A reprodução requer diretório novo para cada versão. As duas cópias da saída de replay documentam a mudança do contador.

## Conectividade e compatibilidade · PASS selecionado

Recalculamos 4731 E/g nativos, 4731 tentativas, 5 jobs, 6 percursos conectados. Cada percurso teve selo de índice um e quatro descidas com auditoria dos extremos e trajetórias em dois níveis. As cinco tarefas usaram respectivamente 450, 795, 2317 (rede), 448 e 721 E/g. A maior diferença de frequência observada nos TS e extremos foi 0,020541 cm⁻¹ no cis gás, abaixo de 0,05. A maior distância entre projetores de grupo foi 1,92e−5 e a maior distância entre trajetórias alinhadas foi 1,74e−4 bohr √u. Ver CORE_PATHS.json, incluindo intervalos de curvatura e horários em segundos. A comparação cis aquosa é contra o controle EVD da IM01-W, não contra o percurso EVR interrompido.

|Sistema HF/STO-3G|ν imaginária em cm⁻¹, sinal negativo|Barreira eletrônica lado − em kcal/mol|
|---|---:|---:|
|NH₃ gás|−1081,377|11,14110|
|HCN/HNC gás|−1248,638|69,25066|
|H₂O₂ trans gás|−48,124|0,07130|
|H₂O₂ cis gás|−685,016|9,13955|
|NH₃ SC01/590|−1227,639|14,49140|
|H₂O₂ cis SC01/590|−589,792|5,48409|

O lado é determinado pelo sinal do vetor próprio e pode mudar de convenção. A barreira trans é muito sensível à PES. Nenhum resultado equivale a ΔG‡ experimental. Não se implementou truncamento canônico, RIJCOSX ou acelerador orbital adicional. O subespaço de S é integral e não há projetor de descarte a transportar.
