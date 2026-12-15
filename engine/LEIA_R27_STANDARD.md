# ADTS R27.1-STANDARD — v0.39.1 interna

15 de dezembro de 2026. Consolidação do escopo de desenvolvimento da etapa 5, não certificação de produção. Nenhum novo funcional, método de busca global, BFE ou APR foi implementado. A busca local padrão é a otimização de sela de primeira ordem já implementada na R22; o objetivo desta revisão é fixar o contrato, não inventar outro algoritmo.

## Entrada única

```text
! PBE0 STO-3G OPTTS
%pal
 nprocs 2
end
%maxcore 500
* xyzfile 0 1 candidato.xyz
```

O XYZ deve ter unidades de ångström e ordem atômica definida. Escolha método, base, carga, multiplicidade e modelo de solvente de acordo com o sistema; o exemplo não é protocolo químico de produção. Instale o ambiente com `bash instalar.sh` ou `bash instalar.sh --use-existing /caminho/python`. Requer as versões de `requirements.txt`; não inclui runtime Standalone. Use `./adts --version`, `./adts doctor`, `./adts candidato.inp --plan`, `./adts candidato.inp`. Use nova pasta e preserve os arquivos de entrada. O `adts` deste pacote e `adts-r27-standard` são idênticos; `adts-r22` e `adts-r27` preservam os drivers anteriores.

## Contrato científico

- OPTTS: uma geometria candidata, um protocolo eletrônico fixo, refinamento local R22 em cartas ponderadas por massas, métrica de coordenadas internas, região de confiança, curvatura negativa, atualizações Bofill/multissecante, avaliação E/g real. Não é NEB, descoberta global nem garantia de encontrar uma sela a partir de qualquer estrutura.
- Confirmação: gradiente cartesiano dentro de gtol (padrão 1e-5 Eh/bohr), classificação de índice 1, ausência de modos internos ambíguos, Hessianas numéricas em dois stencils completos (terceiro se ambíguo). O refinamento e a classificação devem ter sucesso. Nenhuma redução artificial do custo de certificação positiva.
- OPTTS-CONNECT: mesmo OPTTS, seguido de duas discretizações AB2 nos dois sentidos do modo imaginário; quatro mínimos recuperados, extremos concordantes por sentido, distintos no sentido rotulado, trajetórias descendentes concordantes. CONNECT apenas caracteriza uma estrutura já estacionária. Resultado `nuclear_connectivity`, não IRC rigoroso. NH3 é caso de inversão com extremos equivalentes sob permutação dos H.
- SP, ENGRAD, OPT, FREQ continuam tarefas de cálculo, não estratégias concorrentes de busca. ADTSSEARCH histórico e opções experimentais ficam no driver anterior. O GPR opt-in permanece na pesquisa, não no perfil padrão. São rejeitados controles explícitos que o driver não usa (fd_step, branch_step, branch_displacement) e escolhas alternativas de algoritmo (surrogate, mode_directions, branch_integrator, path_agreement_tol).
- Default DFT: Lebedev 100 radiais x 1454 angulares, equivalente a `GridLebedevTight`. Uma grade explícita é preservada; `./adts qualify calculo.inp --output qualificacao.json` usa a mesma interpretação de input e verifica amostras com energia, gradiente, rotações e deslocamentos. A recomendação não altera a grade automaticamente. Referência numérica fina não é limite de convergência nem exatidão química. Grade maior pode aumentar custo. A cavidade de solvente precisa de qualificação independente.
- O orçamento de avaliações limita novas chamadas E/g ou SP e não garante tempo de parede. `incomplete`/`inconclusive` e código 2 não equivalem a sucesso. Checkpoints de outra revisão/protocolo não são intercambiáveis. A classificação padrão não muda o motor eletrônico.
- A identidade do protocolo, massas, elementos, carga, multiplicidade, modelo energético, grade e geometria final (bohr) são armazenados no resumo para auditoria. Os resultados `.out`, `.summary.json`, `.final.xyz`, `.grad`, `.hess`, `.freq`, `.modes.json`, e quando solicitados, quatro arquivos `.branch*.trj.xyz`, registram as evidências. Relatórios detalhados continuam em `.results` e `.logs`.

## Domínio e pendências

HF, PBE, PBE0 e PBE-D2: implementação anterior mantida, com regressões em moléculas pequenas. PBEh com fração explícita de troca não é PBE0 publicado. O ADTS-SOLV não é SMD; erro angular em solvente e silicatos ainda deve ser qualificado. LC-LDA-PBEC experimental: SP/ENGRAD/PLAN, <=40 AOs cartesianas s/p/d, singletos restritos em vácuo; não habilitar otimização/FREQ/conectividade padrão até qualificar continuidade dos pivôs LR. D3 exige biblioteca opcional dftd3; não instalada neste ambiente; tentativa de instalação não encontrou distribuição, e erro explícito sem fallback foi verificado. Não alegar D3 operacional. ADTS-AE: piloto H2, sem parâmetros gerais, não ativado. Não criar novas descrições energéticas até qualificação das atuais.

## Próxima intervenção: qualificação química e computacional

1. Fixar métodos, grade, solvente, base, tolerâncias, geometria e orçamento para comparar no mesmo hardware. Medir JIT frio, E/g aquecido, total, RSS, fases SCF/ERI/XC/solvente, e chamadas de avaliação. Não somar ganhos isolados.
2. Começar com moléculas pequenas e intermediárias, incluindo água, OH-/radical, amônia, dimerização e transferência protônica; avaliar múltiplas rotações e geometrias deslocadas. Repetir comparação independente de E/g e barreiras com referência externa, sem exigir igualdade de métodos diferentes.
3. Para silicatos, usar monômero, complexo reagente, candidato TS, intermediário e produto com o mesmo protocolo; testar PBE0/6-31+G(d,p)-6d/água em geometrias selecionadas, depois sequências e busca completa. A Rota C tem 17 átomos, 233 AOs, 45 graus internos, com 180 avaliações de gradiente nominalmente só para duas Hessianas completas. Verificar custo antes de liberar produção. Comparar âncoras, continuidade de raiz, precisão de grade/cavidade e erros por diferenças finitas.
4. Equivalência entre superfícies: comparar TS de índice 1, alinhamento com correspondência atômica, sobreposição do modo imaginário ponderado por massas, extremos e barreiras relativas dentro de cada método; comparar refinamento independente em ORCA/Gaussian ou outra referência. Não usar energia absoluta de métodos diferentes como barreira. IRC exato permanece pendente.
5. D3: testar dependência real, energia/gradiente e parâmetros, incluindo testes independentes; LC: qualificar trajetória, estado eletrônico e escalabilidade antes de liberar OPTTS. AE: sem parâmetros gerais e fora do perfil operacional. Sem BFE/APR nesta etapa.

O status da etapa 5 é desenvolvimento consolidado no escopo operacional testado, qualificação ampliada aberta. Não é release pública 0.27. A edição LaTeX R22 original e todas as fontes anteriores foram preservadas. Os manifestos históricos descrevem as revisões respectivas; use MANIFESTO_R27_1_SHA256.txt para a distribuição atual.

## Resultados novos registrados

- 19/19 testes de contrato; mathtest/networktest exit 0. Doctor e identificação de versão final aprovados.
- OPTTS final via ./adts: NH3 HF/STO-3G, 39 E/g, 35.56 s incluindo JIT, E=-55.43766531021239 Eh, norma g=1.202697e-06, frequência -1081.376828 cm-1.
- OPTTS-CONNECT HF: 537 E/g, 68.91 s, 4/4 ramos, erro de caminho [0.0029573789140510676, 0.0029482019878951985], barreira 11.141103 kcal/mol.
- PBE-D2 NH3 em grade 75/590: 42 E/g, 263.19 s, E=-55.69636231416933 Eh, norma g=6.723844e-07, frequência -876.767442. Comparação local: RMSD 0.01856784 Å, sobreposição 0.999999999995. Conectividade PBE-D2 na grade nova não calculada.
- LC H2O ENGRAD: exit 0, E=-74.53010642527643 Eh. Preflight LC 18 E/g, 2 rotações e 1 deslocamento, seleção 100/1454; erro angular máximo 5.148764e-07 Eh/bohr; outras grades reprovadas.
- Orçamento 1: exit 2, incomplete, 1 E/g. CLI D3 sem dependência e LC OPTTS recusados, código 2; PLAN exit 0.
- 340 fontes anteriores do motor e 10 scripts de pesquisa preservados byte a byte; quatro novos módulos Python (344 fontes do motor).

As execuções CONNECT, PBE-D2 e LC precederam apenas o ajuste de apresentação do banner/doctor no pacote final; o OPTTS HF, testes de contrato e doctor foram reexecutados no pacote final. Tempos observados, não benchmark controlado. O JSON R27_1_results.json registra os dados e limitações.
