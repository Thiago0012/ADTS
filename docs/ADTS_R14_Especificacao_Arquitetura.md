# ADTS v0.26 (R14) — Especificação de arquitetura e critérios de aceitação

**Estado:** proposta técnica, 11/12/2026. Não constitui código implementado nem certificação. Baseline: v0.25 R13; preservar a execução da Rota C em andamento. Não migrar checkpoints entre versões sem teste explícito de compatibilidade.

## 1. Princípios
- Interface simples `adts job.inp`; saída em inglês, texto plano sem códigos ANSI, identidade ASCII própria. Preservar motor independente e rigor numérico. Não copiar logotipo nem declarar compatibilidade ORCA sem testes.
- Separar relatório humano (`.out`), eventos estruturados (`.events.jsonl`), diagnóstico técnico (`.debug.log`, opcional), resultados finais e scratch. Um único gerador de eventos alimenta todos os formatos.
- Distinguir resultado eletrônico, convergência geométrica, classificação vibracional, conectividade, conclusão operacional e completude da busca. Nenhum deve substituir o outro.

## 2. Diagnóstico da v0.25
Código auditado: R12/report_r13.py, run_r13.py, gradient_r12.py; manual R13 e exemplo NH3. O relatório registra eventos chave=valor e imprime input, geometria e energia. As trajetórias já distinguem amostras de MEP, mas .opt.trj.xyz agrega ciclos de contextos diferentes e não apresenta o contexto no comentário XYZ. O diretório _caminhos guarda amostras por par, candidatos e ramos; não exporta automaticamente um percurso molecular separado para cada rota ranqueada. A Hessiana atual é projetada e não é formato ORCA. Retomada é por avaliação E/g completa, não pelo estado intermediário do SCF/gradiente/otimizador. Em gradient_r12.py, tile e chunk são limitados a 16; um laço prange por pivô pode ficar subutilizado acima de 16 threads. Medir antes de alterar.

## 3. Contrato do relatório humano
Seções, na ordem de execução: banner/versão/build/citação; ID e hora do job; input literal e opções efetivas; composição/carga/spin/geometrias/ordem atômica; método/base/contagem de funções/grade/solvatação/tolerâncias; hardware, afinidade, threads e limites reais de memória/disco; preparação de integrais e Cholesky; SCF em colunas (ciclo, energia Eh, delta E Eh, norma do resíduo e duração); decomposição energética apenas de termos disponíveis; gradiente e suas contribuições; ciclos de otimização e critérios; exploração adaptativa; candidatos e razões de rejeição; classificação de mínimos/TS, frequências e conectividade; ranking e cobertura da busca; resultados disponíveis e caminhos relativos; tempo de parede/CPU, pico RSS, I/O quando mensurável; estado final e exit code.

Cada avaliação deve ter ID curto legível + ID completo nos dados estruturados; contexto de etapa, nó/candidato e ciclo. Mensagens INFO/WARNING/ERROR com código estável, contexto, causa verificada ou hipótese explicitamente rotulada, ação recomendada, arquivos preservados. Fim abrupto sem marcador final = estado desconhecido/interrompido até reconciliação. Não inventar resultados de módulos não calculados. Níveis de saída propostos NORMAL/VERBOSE/DEBUG; detalhes técnicos não se perdem se nível normal omitir mensagens repetitivas. Retomada gera sessão separada e deduplicação de registros.

## 4. Estrutura de diretórios proposta
```
Rota_C/
  Rota_C.inp
  RC.xyz
  PC.xyz
  Rota_C.out
  Rota_C.summary.json
  Rota_C.energies.csv
  results/
    manifest.json
    endpoints/RC/initial.xyz, final.xyz, optimization.trj.xyz, convergence.csv
    endpoints/PC/...
    stationary_points/MIN_000/geometry.xyz, properties.json
    stationary_points/TS_000/geometry.xyz, frequencies.csv, hessian.*, modes.*
    network/nodes.csv, edges.csv, paths.csv, network.json
    mechanisms/PATH_001/path.json, profile.csv, stationary_points.xyz, segments/
    mechanisms/PATH_002/...
    candidates/CAND_000/...  # inclusive rejeitados, com motivo
  logs/events.jsonl
  logs/debug.log            # opcional
  .adts_work/              # checkpoints e ponteiros para scratch
```
Os nomes e níveis acima são decisões propostas. Não escrever arquivos vazios como se fossem resultados. Exportação com manifest e caminhos relativos; referências a estruturas únicas para evitar duplicações de Hessianas. IDs persistentes (não iguais ao ranking), unidades explícitas, schema versionado, checksum dos artefatos finais e identidade de inputs/modelo/build. Escrita atômica de snapshots e tratamento de interrupções; retenção de scratch por política, nunca remover entradas ou checkpoints necessários. Compatibilidade com nomes antigos via exportação explícita, não duplicação obrigatória.

## 5. Semântica científica de trajetórias
Separar avaliações eletrônicas (inclusive deslocamentos/rejeições), passos geométricos aceitos, amostras de exploração, ramos de conectividade, IRC (somente se algoritmo IRC executado), MEP (somente se critérios correspondentes satisfeitos), modos vibracionais e sequência de pontos estacionários. Cada XYZ com coordenadas em angstrom, ordem de átomos invariável e comentários de frame contendo ID, etapa, unidade, energia Eh, estado e origem. Perfil com índice, segmento, coordenada de reação definida, energia absoluta Eh, relativa kcal/mol e referência; se o caminho for reconstruído, indicar segmentos e lacunas sem interpolar como dados calculados. Um caminho de grafo não é necessariamente uma trajetória contínua; exportar segmentos por sentido e só concatenar quando conectividade/geometria verificadas. Validar leitura em Molden/Avogadro/Jmol ou LQCViw conforme suporte; XYZ não contém por si só Hessiana/modos/ligação química. Não disfarçar formatos nativos como ORCA/Gaussian. Exportação documentada e testada de modos, quando disponível.

## 6. HPC / NPAD
Instalação sem sudo em diretório de usuário, ambiente Python isolado e dependências fixadas; build/wheelhouse offline compatível com versão Python/arquitetura/GLIBC do nó. Verificar modules e quota reais; não assumir internet em compute nodes. `adts doctor` proposto: versões, compilação JIT, permissões, memória cgroup, afinidade, scratch, dependências e teste mínimo. Um processo Python multithread; não usar MPI nem 32 tasks independentes. Perfil Slurm: 1 node, 1 task, cpus-per-task=32, mem=112G como exemplo sujeito à partição e disponibilidade, maxcore=3000 MiB/thread (93,75 GiB de orçamento), margem para runtime. Não lançar cálculos pesados no login. Scratch autorizado por job, limpeza segura, publicação incremental de resultados leves em armazenamento persistente, cópia antes de expiração de scratch. Testar sinal de limite de tempo e checkpoints; não prometer retomada no meio do gradiente até implementá-la. Não compartilhar segredos nem enviar dados automaticamente.

## 7. Desempenho e testes de aceitação
- Baseline: Rota C v0.25, quatro threads, maxcore 700; preservar dados atuais. Medir primeira E/g completa e comparar mesma geometria/modelo/tolerâncias, não mudar PBE0/solvatação para simular aceleração.
- Testes equivalentes em 4, 8, 16, 32 threads no mesmo tipo de nó, com orçamento fixo quando possível; depois comparar estratégias RAM/disco. Wall time por módulo, CPU, pico RSS, tamanho e taxa de I/O, speedup/eficiência. Ajustar tile/chunk por memória e threads; evitar oversubscription BLAS/Numba. Profiling antes de otimizar Fock, adjunto e gradiente de dois elétrons. Validar densidade inicial reaproveitada, screening e estratégias RAM/disco contra referência; nenhuma redução silenciosa de precisão.
- Regressões H2 HF e NH3 TS, gradiente por diferenças centrais com convergência de passo, testes de simetria e conservação translacional/rotacional quando aplicável; comparação PBE0 com referência equivalente, separar modelo de solvatação ADTS de SMD. Definir tolerâncias antes de testar, reportar erros absolutos/relativos e sensibilidade a grade/Cholesky. Verificar frequência imaginária e conectividade para cada TS; classificação de candidato não é mecanismo confirmado.
- Testes de saída: parsing de eventos, consistência CSV/JSON/XYZ, ordenação e IDs de frames, duas rotas com intermediário compartilhado, rejeição de candidato, busca incompleta, recuperação e ausência de duplicatas, execução concorrente, disco cheio, memória insuficiente, SCF não convergido, interrupção, timeout e inputs inválidos. Nenhuma perda de dados nem sobrescrita inadvertida. Teste de instalação limpa e offline no NPAD, smoke test e benchmark antes da busca real.
- Critério de release: testes reproduzíveis, logs e manifesto; declarar o que passou, falhou, não foi executado. Validação do benchmark integral da Rota C e concordância científica independente permanecem requisitos, não resultados já obtidos.

## Referências de projeto
- ORCA 6.1: https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/output.html ; https://www.faccts.de/docs/orca/6.1/manual/contents/structurereactivity/neb.html ; https://www.faccts.de/docs/orca/6.1/manual/contents/quickstartguide/troubleshooting.html
- Q-Chem: https://manual.q-chem.com/latest/Ch3.S6.SS1.html ; https://manual.q-chem.com/latest/Ch2.S2.SS3.html
- Psi4: https://psicode.org/psi4manual/master/external.html
- Gaussian output, LMU: https://zipse.cup.uni-muenchen.de/teaching/computational-chemistry-2/topics/a-typical-gaussian-output-file/
- Slurm: https://slurm.schedmd.com/sbatch.html
- NPAD, exemplo de ambiente de pesquisa UFRN: https://lappsufrn.gitlab.io/mamute/dev/dev/supercomputers/ . Portal oficial NPAD não acessível durante a consulta; políticas de quota, módulos, partição e permissão de instalação precisam de confirmação na conta do usuário.
