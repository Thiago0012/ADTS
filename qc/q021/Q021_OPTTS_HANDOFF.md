# R31.4-Q02.1 · Continuidade do OPTTS

Base imutável da Q02 `0b92bdb2cae5515b95a8eb92051b0cc2c8966555`. Branch `research/r314-q021-optts-recovery`. Sessão GeoCore Relay `bd009546-c1a4-4645-9e5d-d5ea15809d08`. A ponta está no recibo Q021_COMMIT.txt. Este experimento termina na Q02.1.

**Recomendação para a próxima campanha.** Preservar a carteira Q02 e o classificador Q01. Usar AB como ensaio pareado perto de TS conhecidos. Reservar a inversa hierárquica para estagnação com forte componente torsional, centro admissível e modelo de índice um separado. Uma rápida redução do resíduo pode coexistir com perda de estabilidade transversal. Tratar a checagem de sinal do segundo modo como prioritária antes de prolongar uma busca.

## Evidência que muda a decisão

| Caso | Evidência | Decisão |
|---|---|---|
| Malha histórica | 134/164 local, 130/164 R22 e 150/164 carteira, com decisões e custos preservados por caso | Regressão do caminho original aprovada |
| Holdout 3140299 | Q02 2/12, A 5/12, AB 8/12, ABC 8/12. Custos 1842, 962, 1134 e 1142 | Preferir AB entre as políticas novas desta família |
| NH₃ | 6 gás + 1 SC01, certificado reproduzido por chave, desvio máximo de frequência 0,01044 cm⁻¹ ou menos | Controles preservados |
| Cl⁻ + CH₃Cl | Q01 recusou a precisão eletrônica inicial. Com Cholesky 10⁻¹⁰, 12 modos resolvidos e um imaginário de 425,597712i cm⁻¹ | Referência nuclear local, sem restrição de simetria |
| HF_TS2 | Recuperação parcial. Gradiente inicial 2,74000716×10⁻³ e melhor aceito 7,63607822×10⁻⁵ Eh/bohr | Recusar certificado e IRC nesse centro |

### SN2

Carga −1, multiplicidade 1, 44 elétrons, 80 funções HF/6-31+G(d,p)-6d cartesianas em fase gasosa. C,H,H,H,Cl,Cl. O diagnóstico compara a curvatura escalar de E com a diagonal obtida por diferenças do gradiente na mesma carta. Na segunda malha o erro máximo passou de 3,51025×10⁻⁵ para 7,31751×10⁻⁷ Eh/(bohr² u) ao apertar chol_tol de 10⁻⁸ para 10⁻¹⁰. O posto continuou variando. O teste sustenta sensibilidade à precisão do ERI, sem isolar um pivô específico. As duas sessões são matematicamente separadas. A referência inicial esgotou 85 consultas, deixando três malhas completas e parte da quarta. Os dois primeiros testes da identidade falharam.

A referência ClT tem E = −958,6282542218853 Eh e ||G|| = 4,42944×10⁻⁸ Eh/bohr. As derivadas de r15 e r16 no modo têm sinais opostos (−0,311357 e +0,311358 u⁻¹ᐟ²). Diferença na magnitude da imaginária ante o PySCF arquivado, cerca de 0,00076 cm⁻¹. O sinal de um autovetor isolado é arbitrário.

| Semente em (v₀,v₁) | Política | Busca + Q01 | Novas | Norma G em Eh/bohr | Distância ao controle em bohr√u |
|---|---|---:|---:|---:|---:|
| (+0,04, 0) | Q02 | 3 + 54 | 57 | 6,97392×10⁻⁸ | 4,81309×10⁻⁶ |
| (+0,04, 0) | AB | 3 + 54 | 0 | 6,97392×10⁻⁸ | 4,81309×10⁻⁶ |
| (−0,12, +0,037) | Q02 | 4 + 54 | 58 | 5,55646×10⁻⁷ | 5,52038×10⁻⁵ |
| (−0,12, +0,037) | AB | 4 + 54 | 57 | 4,46770×10⁻⁸ | 5,26113×10⁻⁶ |

Cada política consumiu 115 consultas lógicas nas duas sementes, das quais 108 foram para certificação. Sobreposições >0,9999999999. Na semente reservada o passo AB teve norma 0,124221 na fronteira elíptica 0,08. A Q02 permaneceu no raio euclidiano 0,08. Nenhuma busca partiu de reagentes separados. Não reutilizar os valores de barreira de uma campanha anterior como resultado atual.

### Si(OH)₄

Usar o replay de G4/history do Q02, não arredondar o XYZ. A cópia do pacote difere em até 4,723×10⁻¹³ bohr da geometria de referência. A original difere em 2,22×10⁻¹⁶. A nova avaliação reproduziu exatamente a energia e o vetor de gradiente Q02 no centro, com outra identidade de software. O modelo central provisório junta 8 pares promovidos e 13 adicionais. Condicionamento 1831,46 → 427,75 na matriz do subproblema. O passo Newton de norma 3,06308 perde 97,39% sob raio esférico 0,08. O modo negativo e o estável mais mole têm 98,29% e 92,31% da resposta quadrática ponderada em torções. São participações na métrica química, não frações de energia. A componente do erro do modelo nos modos rígidos domina as primeiras recusas. Grafo inalterado nessas tentativas.

| Política | Consultas lógicas | Novas | Melhor norma de G aceita | Saída |
|---|---:|---:|---:|---|
| A | 88 | 42 | 0,00261792064 | Reserva Q01 protegida |
| AB | 61 | 14 | 0,00246165969 | Estagnação |
| C | 77 | 31 | 0,00007636078 | Relaxação não fechou |
| Atualização única | +43 | 42 | Mesmo centro | Segundo modo negativo |

As três buscas incluem o mesmo prefixo lógico de 45. Referência Q02c histórica com 141 chamadas e gradiente final 0,00266723339. Em C foram aceitos 20 passos, distância ao início 2,29391 bohr√u. O modelo secante final previa λ₂ ≈ +7,45×10⁻⁵. A atualização central deu −8,66×10⁻⁶. As sondas independentes em h = 0,003 e 0,0015 deram −7,05 e −7,59×10⁻⁶, e as diferenças escalares de E deram −7,35 e −7,48×10⁻⁶ nas mesmas unidades. A projeção de G nesse modo vale 2,3021×10⁻⁵ e a participação torsional 98,54%. A primeira direção manteve sobreposição 0,985. O problema remanescente é a estabilidade do complemento transversal.

Para investigar posteriormente, abrir G3/C/data.json, G3/refresh.json e G3/soft/data.json. Preservar a numeração e a geometria exata em best[1]. Distinguir o segundo modo da instabilidade inicial. Uma futura comparação deve testar atualização antecipada do bloco mole contra a atualização tardia, mantendo um conjunto de sondas externas. Nenhum desenvolvimento dessa etapa foi iniciado.

## Reprodução e auditoria

- Os módulos em research/q021 dependem de engine/R12 no caminho de importação. Teste rápido a partir da raiz com `python qc/q021/test_recovery.py`. A API `molecular.recover` recebe Session, coordenadas em bohr, elementos, prior na carta corrente, política, reserva e pares da troca. A chamada `curved.curved` usa o mesmo contrato nuclear e requer um dicionário de auditoria. O prior deve ser reconstruído ou transportado explicitamente. Os executores de referência são laboratory.py e silicon.py.
- Para auditoria offline, extrair os seis volumes Q021_G*.zip no mesmo diretório raw. Executar `sha256sum -c /caminho/Q021_SHA256SUMS.txt` dentro de raw. O manifesto lista os hashes do código e dos volumes. Os arquivos originais de execução contêm caminhos da máquina de origem e identificadores de protocolo.
- Para reproduzir os scripts, usar diretório LAB próprio, ROOT apontando para a raiz desta branch, OLD apontando para raw da Q02, SRC para o pacote científico e PKG para os testes integrados P01. No G0 o caminho local dos volumes Q02 é /workspace/shared/downloads/Q02. Definir NUMBA_NUM_THREADS=2 e OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=MKL_NUM_THREADS=1. A API limita os pools a dois durante avaliações. Versões em G0/runtime. Não instalar P01 sobre a árvore atual.
- Reexecutar apenas se necessário. Em um LAB de reprodução, copiar os insumos, sem resultados prévios. Usar g0.py, algebra.py, os controles em G1, bench.py com sementes 3140210 e 3140299, e nh3.py. Em G2 executar `python engine/R12/run_r314.py "$LAB/raw/G2/Cl.inp"` e `bash qc/q021/after_cl.sh`. O segundo comando é a fila específica desta campanha, inclusive ClT se houver recusa. Certificações completas são caras.
- G3 usa diagnose.py, chart_test.py e curved_test.py, depois after_sn2.sh. extend.py é específico à única extensão documentada, soft.py apenas às sondas finais. G4 utilizou `SN2_REF=ClT python qc/q021/laboratory.py IRC 87` e irc_audit.py. A verificação final usa g5.sh, results.py, gates.py e pack.py. O arquivo de recuperação contém secantes, custos, chaves, recusas e modelos. Os volumes contêm também todas as tentativas e os checkpoints.
- Somar somente scope=job para tentativas físicas. Entradas de controle analítico, histórico, replay e branch não são ensaios físicos adicionais. Os inputs .inp de jobs de API fornecem a configuração eletrônica. A operação nuclear, o orçamento e o raio efetivo são os do script e policy.json.

## IRC, regressão e decisão final

G4 usou a referência ClT, 55 consultas idênticas de disco e 32 avaliações novas. Houve 4 chamadas de lançamento e 28 na primeira combinação de sinal e resolução. Dos nove pontos salvos (origem, lançamento e sete passos aceitos), todos os incrementos de energia foram negativos. O arco foi 0,161216 bohr√u. r15−r16 passou de 0 a +0,100388 bohr. Nenhum extremo certificado. Não existe aresta de reação aprovada. Ver G4/Q021_IRC_PATH.csv para a trajetória aceita e os registros originais para as tentativas.

O piloto de custo foi definido em G4/preflight.txt antes da primeira avaliação de IRC. Para a distância aproximada de 5,70315 bohr√u ao complexo arquivado, extrapolar os 28 gastos por 0,161216 de arco a quatro caminhos daria cerca de 4.170 avaliações na mesma densidade ou 6.151 se a malha fina dobrasse a densidade, incluindo 208 de estênceis mínimos nos extremos. São estimativas locais sensíveis a mudanças de passo. Não se mediu o custo total nem se provou impossibilidade de uma conexão mais barata. A cota era 550 novas. O teste encerrou por viabilidade, sem redesenhar o IRC.

**CONDITIONAL.** 492 tentativas físicas em 1.200 inicialmente autorizadas no plano experimental, incluindo duas incompletas por interrupção. G2 consumiu 314, G3 consumiu 146 e G4 consumiu 32. Passaram os testes unitários de Q01 (5), Q02 (5), QC (15) e recuperação (4), os 19 grupos integrados e os controles de 45 dimensões. Os SHA dos seis arquivos congelados permaneceram idênticos. A árvore engine é a mesma da base. Ver Q021_GATES.json e Q021_RESULTS_FINAL.csv em results.
