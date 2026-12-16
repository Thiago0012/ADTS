# ADTS-QC — R31.1 | infraestrutura de qualificação

O código científico permanece R30. A revisão QC não cria outro método de busca e não promove uma versão estável. A referência congelada é o commit `2c638959f33bb76a48dd9907c890c87c4e8450fa` e o pacote RC1 de qualificação local identificado em `baseline.json`. Os hashes dos inputs e referências são verificados antes dos testes. Alterações de referência exigem revisão documentada; nunca ajustar tolerância para aprovar um erro sem justificativa científica.

## Uso

No checkout do GitHub, o motor fica em `engine/`. No ZIP integrado RC1, `--engine` deve apontar para a pasta `ADTS_v0.27_RC1` (onde estão `adts` e `R12`). Instalar o ambiente do motor antes de rodar; usar o Python com NumPy para a análise de rotações. D3 precisa de `dftd3` no ambiente do motor. Não há fallback D2.

```bash
python qc/test_qc.py
python qc/run.py --list
python qc/recheck.py  # código 2 é esperado: a SN2 em solvente falhou na campanha original
python qc/run.py --engine engine --profile smoke --output qc_runs/R30_smoke
python qc/run.py --engine engine --profile electronic --output qc_runs/R30_electronic
python qc/run.py --engine engine --profile sn2 --output qc_runs/R30_sn2
python qc/run.py --engine engine --cases sn2_hf_hess sn2_search --output qc_runs/R30_reactive
python qc/run.py --engine engine --profile angular --output qc_runs/R30_angular
```

Cada execução exige diretório novo. O catálogo usa duas threads e conserva os inputs originais, incluindo `%maxcore` específico de cada caso. O timeout é por trabalho, não um SLA; `--timeout` pode impor teto menor. Não modificar os inputs congelados durante comparação. Para retomar trabalho caro, preservar o diretório e utilizar o `--resume` do ADTS diretamente após verificar protocolo/checkpoints; uma execução nova do QC nunca reaproveita silenciosamente um arquivo final anterior. `report.json` é atualizado atomicamente após cada caso. Uma interrupção externa brusca pode deixar o estado `running`; isso nunca equivale à aprovação. Os casos não executados são registrados na conclusão normal. `PASS_SELECTED` significa somente que a seleção passou; não autoriza lançamento. `EXPECTED_REJECTION` confirma comportamento de erro controlado, não sucesso químico. `TIMEOUT`, `FAIL`, `NOT_EVALUATED`, `INTERRUPTED` e `ENGINE_CHANGED` impedem aprovação. O código de saída 2 indica não aprovação. O fingerprint é de arquivos do motor selecionados (launcher, requirements e R12 sem caches); não substitui a identificação Git nem um lock completo de dependências. O log de `doctor` registra o ambiente real do motor.

## Contratos científicos

- Mesma geometria, átomos, carga, multiplicidade, método e base. Referências SN2: PySCF, base cartesiana 6-31+G(d,p)-6d, 80 AOs. Comparação DFT admite diferenças de quadratura (não é erro químico absoluto). A energia/gradiente devem respeitar os limites congelados em `catalog.json`.
- H2 e NH3: regressões nativas de energia, espectro, gradiente estacionário, índice e dois stencils; não confundir com validação universal. Frequências SN2: espectro PySCF congelado e tolerância piloto de 2 cm^-1.
- Rotação: alinhamento Kabsch próprio, geometria coincidente e máximo da norma vetorial da diferença de gradiente por átomo, alvo 1e-5 Eh/bohr. O teste não substitui qualificação de cavidade ou de continuidade em outras geometrias. A orientação de referência deve ser não degenerada para o teste atual.
- Reprovações históricas não são removidas. `recheck.py` reproduz as métricas de arquivos antigos sem calcular novamente. As referências importadas são um subconjunto dos ZIPs originais; os hashes desses ZIPs estão em `baseline.json`.

## Porta de integração (obrigatória)

1. Uma hipótese/defeito por alteração, perfil congelado, diff revisado e resultados brutos preservados. Nenhum novo método de busca nesta frente.
2. Testes unitários e regressões relevantes sem falhas, seguidos de pelo menos um teste químico representativo do defeito. Comparar candidato e base nas mesmas geometrias e configurações. Falha conhecida continua aberta até ser resolvida ou explicitamente retirada do domínio suportado.
3. Desempenho: medir separadamente aquecimento JIT e execução aquecida; mínimo 3 repetições serializadas em cada versão na mesma máquina, mesma afinidade, threads, memória, bibliotecas, carga e protocolo. Registrar mediana, dispersão, RSS, número E/g, ciclos SCF e perfis ERI/gradiente/solvente. Não trocar precisão por tempo; sem comparação controlada não declarar aceleração. Meta inicial para R31.2: reduzir tempo mediano de E/g SN2 em pelo menos 20% mantendo critérios de energia e gradiente; essa meta é provisória e não foi demonstrada.
4. Transferibilidade: alinhamento e mapeamento atômico, índice 1 nas duas superfícies, sobreposição do modo ponderada por massas, transformação e extremos correspondentes; registrar barreiras separadamente. Uma única sela não prova cobertura de mecanismos. Conectividade descendente não é IRC formal.
5. Qualificação de distribuição: instalação limpa, suite de aceitação e escalabilidade em máquina alvo; ainda há pendências explícitas em `catalog.json`. Não aprovar v0.27 estável com base em um perfil selecionado.

## Estado da R31.1

15 testes do novo controle passaram. `contracttest`, `mathtest`, `networktest` do R30 passaram pelo executor na primeira bateria. O executor foi interrompido externamente durante H2; seu arquivo final registra energia/frequência idênticas à referência e saída interna normal, mas não houve confirmação do código externo. NH3 e orçamento não foram iniciados nessa bateria. `recheck.py` confirma quatro comparações SN2 com referência e reproduz a reprovação angular do solvente. Nenhum novo cálculo completo SN2 nesta revisão. O catálogo não implica qualificação química de todos os casos; R31.2 começa pelo custo bielectrônico. O runner foi endurecido após a primeira bateria (doctor, verificação de identidade molecular e código de saída em caso de alteração do motor); repetir smoke da versão final no ambiente de execução.

## Fundamentos

Wilson et al., Best Practices for Scientific Computing, PLOS Biology (2014), https://doi.org/10.1371/journal.pbio.1001745 — regressão, automação, profiling antes de otimizar.
Wilson et al., Good enough practices in scientific computing, PLOS Computational Biology (2017), https://doi.org/10.1371/journal.pcbi.1005510 — proveniência, dados brutos, organização.
MolSSI QCArchive, https://qcarchive.molssi.org/ — inspiração para separar geometria, especificação de cálculo e resultado, com metadados e rastreabilidade. ADTS-QC não depende do serviço QCArchive.

## R31.2 — seleção explícita do candidato eletrônico

O catálogo, referências e tolerâncias da R31.1 permanecem congelados. `--launcher adts-r312` seleciona o candidato de desempenho; sem essa opção, `adts` continua com a rota eletrônica R30. A seleção é registrada com hash do launcher e fingerprint do motor. Os checkpoints são incompatíveis entre os dois protocolos; não reutilizar diretórios de jobs de uma versão na outra.

```bash
python qc/run.py --engine engine --launcher adts-r312 --cases nh3_ts sn2_hf --output qc_runs/r312_native
python qc/run.py --engine engine --launcher adts-r312 --profile smoke --output qc_runs/r312_smoke
cd engine
./adts-r312 perftest kernel /tmp/r312_kernel.json 3
./adts-r312 perftest sn2 /tmp/r312_sn2.json 3
```

O candidato mantém o mesmo SCF, critérios de Cholesky, derivadas analíticas, modelo de dispersão, protocolo OPTTS e saídas. O único núcleo alterado é a avaliação Coulombiana de ERIs s/p/d e suas derivadas; LC permanece no backend experimental R26. Nenhuma mudança de tolerância, screening padrão ou funcional. O comando `perftest` mede o caminho de API molecular com uma inicialização SCF independente a cada avaliação; a repetição de uma geometria não usa cache de resultados. O primeiro par aquece JIT; a ordem dos pares medidos alterna. RSS registrado em um processo comum é máximo acumulado e não mede o consumo isolado de cada versão. `PASS_SELECTED` continua insuficiente para liberar versão estável.
