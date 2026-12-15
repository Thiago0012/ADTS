# ADTS R28-QUAL — v0.40 interna

15 dezembro 2026. Consolidação da Etapa 5. Base original: R27.1-STANDARD. Nenhum novo funcional, algoritmo de busca global, BFE ou APR. A etapa 5 não está certificada para produção. A numeração pública planejada é separada da interna.

## Alterações operacionais

- `contract_r28.py`: verifica antes da execução método e backend, ocupações compatíveis com a base, multiplicidade de DFT, parâmetros ax/omega, limites LC, disponibilidade de dispersão, domínio de momento angular e coordenadas. Átomo isolado pode usar SP/ENGRAD; não possui frequência vibracional interna. Não converte automaticamente entre estados de spin ou métodos.
- `oracle_r28.py`: valida geometria de cada avaliação, fechamento de todos os termos da energia, identidade do modelo, resíduo SCF, traço de densidade, finitude de S2, forma e fechamento das contribuições ao gradiente. Confere checksum, chave, protocolo, geometria e conteúdo de checkpoints, retorna cópia do gradiente e reconstrói a tabela de energias no replay. Os limites são controles numéricos, não prova de estado eletrônico correto. Orçamento conta novas avaliações por sessão; interrupção não equivale a sucesso.
- `run_r28.py`: mantém algoritmo R22 de otimização local, Bofill/curvatura/região de confiança e duas Hessianas completas para aprovação. OPTTS-CONNECT acrescenta verificação AB2 de ramos (não IRC certificado). FREQ distingue estrutura não estacionária de espectro inconclusivo/ambíguo. A meta não é localizar sela a partir de qualquer geometria.
- `solvent_r28.py`, `engine_r28.py`, `gradient_r28.py`, `energy_r28.py`: retêm a matriz densa original da cavidade somente se a estimativa conservadora 8(3M²+12BM) <= 40% do orçamento efetivo. Fatorização de uma cópia e residual com matriz original, sem alterar a cavidade, polarização, potenciais, tolerância, quadratura ou derivadas. CG inalterado; fallback explícito para residual direto se não cabe. E/g usa o mesmo campo de reação da R16. LC continua no backend limitado R26. Dispersão geométrica R24 mantida.
- Planejamento verifica memória por fase, custo denso e LR, disco da matriz de potencial e informa solver previsto. Não é limite rígido de RSS nem previsão de tempo. Rank real desconhecido antes do cálculo; a checagem dinâmica continua necessária. O modelo da cavidade não é SMD.
- `qualify_r28.py` utiliza o mesmo parser e contrato E/g. Pré-qualificação é amostral, sem mudança automática de grade na trajetória. `doctor_r28.py` indica disponibilidade de D3 e domínio LC.

## Interface padrão e organização

Instalação de código-fonte: `bash instalar.sh` ou `bash instalar.sh --use-existing /caminho/python`; requisitos em requirements.txt. Não inclui runtime Standalone. `./adts --version`, `./adts doctor`, `./adts calculo.inp --plan`, `./adts calculo.inp`. O novo padrão guarda tudo em `calculo.adts/`, sem escrever ao lado de outras estruturas. Arquivos de entrada originais permanecem no local de origem. `--flat` preserva layout anterior se necessário; `--output-dir caminho` escolhe pasta explícita. Use `--resume` somente com mesmo input, arquivos dependentes e build; resultados anteriores são arquivados, logs e checkpoints preservados. Não misture revisões. `adts-r27.1` preserva o launcher anterior.

```
calculo.inp
calculo.adts/
  calculo.out
  calculo.summary.json
  calculo.final.xyz
  calculo.grad
  calculo.freq / calculo.hess / calculo.modes.json  (quando solicitados)
  calculo.energies.csv
  calculo.branch*.trj.xyz  (quando solicitados)
  calculo.json            (registro detalhado)
  calculo.results/       (evidências e manifesto)
  calculo.logs/          (eventos, diagnóstico, previous_exports/)
  .adts_work/            (checkpoints e fonte copiada)
```

Arquivos finais não são garantia de convergência: ler status e exit_code no resumo. Arquivos não aplicáveis à tarefa não são produzidos. Incomplete/inconclusive retorna 2. O orçamento não deve ser aumentado silenciosamente. Um exemplo de input é `! PBE0 STO-3G OPTTS` com %pal, %maxcore e geometria XYZ; não é protocolo de produção para silicatos. O qualificador pode indicar uma grade candidata, mas deve ser repetido com várias orientações/geometrias e não certifica a cavidade.

## Evidências reais e limites

- Pacote R27.1 verificado pelo manifesto antes da intervenção. 344 fontes Python do motor e 10 scripts de pesquisa preservados byte a byte; 9 novas fontes do motor (353 cumulativas). Os dois launchers atuais/históricos estão separados.
- Primeira bateria R28 pré-integração do cache denso: nove cálculos concluídos e uma falha intencional de orçamento. Inclui RC arquivado da Rota C, HF/STO-3G, 17 átomos/65 AOs, carga -1, E=-1166.0137922015022 Eh, 606 fatores Cholesky, 100.12 s (SCF 0.77 s, Cholesky 37.88 s, gradiente dois elétrons 59.39 s), pico RSS do processo 584.9 MiB. Não é Rota C completa; não foi repetido após integração do cache denso, que não atua em vácuo. Não publicar coordenadas privadas no repositório.
- Bateria final após cache denso: 8 cálculos concluídos e uma falha intencional corretamente retornada. H átomo, H2 OPT e FREQ não estacionária, OH radical UPBE0/6-31+G(d,p)-6d, água PBE0/GC2, LC água, PBE-D2 água, NH3 OPTTS. NH3: chute diferente de R27.1, 46 E/g, E=-55.43766531021018 Eh, norma g=1.54934e-7 Eh/bohr, freq imaginária -1081.37894 cm-1, índice 1. A equivalência energética com a sela anterior é favorável; não há novo CONNECT ou IRC nesta bateria. H2: 9 E/g, E=-1.1175058851570947, g=7.27124e-7, freq=5481.27276. FREQ não estacionária: status explicitamente não estacionário. H átomo: g=0. Orçamento 1: exit 2, incomplete.
- 31/31 testes de contrato (antes e depois da integração densa); mathtest/networktest exit 0 executados na primeira R28, sem alterar algoritmo após isso. Retomada real da versão final H2: 0 novas avaliações, 9 reutilizadas, energia idêntica, tabela de energia regenerada, manifesto 18 entradas e zero divergência. Pré-plano de 233 AOs/GC2-590 passou na estimativa, solver CG, 10.030 pontos, 2.187 GB de potencial, pior caso fator+adjunto 11.891 GB de disco. Plano com 2 MiB rejeitado. Não implica viabilidade de uma execução real.
- Cache denso: 1770 pontos, 8 RHS sintéticos, cargas idênticas, resíduo recalculado pelo operador original 4.60e-14, 1.5586 s vs 0.03153 s, 25,063,200 bytes retidos. Não é aceleração integral. Água real PBE0/STO-3G/GC2-590: duas avaliações antigas e duas novas, energia e gradiente idênticos, tempos antigos 5.448/5.730 s e novos 6.358/4.464 s, primeira chamada do novo caminho pode incluir compilação e execuções concorrentes; não estimar speedup geral a partir deles. Aceleração do kernel não corrige erro angular.
- FD direcional na água GC2 (h=.001 e h/2 bohr, grade 75/590): erro 7.41e-8 Eh/bohr, rotação independente 1.186e-5 (reprova meta 1e-5). LC água: erro direcional 7.39e-8, rotação 3.83e-6, aprovada na amostra. Bateria inicial com radical OH interrompida após quatro minutos sem resultado de FD concluído; OH ENGRAD isolado bem-sucedido. Nenhuma conclusão direcional sobre esse caso.
- CLI qualify da água GC2: seis E/g, uma rotação, nenhuma geometria deslocada; grades 75/590 e 100/1454 aprovadas, 50/302 rejeitada. A primeira grade falha para outra rotação (acima); mantenha perfil padrão mais fino e aumente cobertura da qualificação. Não afirmar precisão angular global.

## Pendências explícitas

Não há garantia de cálculo para qualquer elemento/base/carga ou de ausência de gargalos. D3 biblioteca opcional indisponível; sem fallback. LC apenas SP/ENGRAD/PLAN restrito a 40 AOs, singletos restritos em vácuo; qualificação de continuidade e trajetória pendente. AE não parametrizado para famílias químicas. GC2 requer validação angular e física ampliada, não equivalência SMD. Hessianas têm sensibilidade a pivôs e ruído eletrônico; não houve validação externa, IRC rigoroso, busca integral de silicato nem teste NPAD. As fontes e dados anteriores foram preservados. Etapa 5 permanece em qualificação; não iniciar BFE/APR. O manual LaTeX R22 foi preservado, revisão editorial não incluída neste pacote.
