# R31.4-Q01 · qualificação experimental

Ler primeiro [o handoff](Q01_HESS_FREQ_HANDOFF.md), [o método](Q01_METHOD.md), [as limitações](Q01_LIMITATIONS.md) e [os gates](results/Q01_GATES.json). Os sete certificados em results/certificates contêm os stencils e modos completos. Q01_MANIFEST.json identifica a versão e os quatro volumes externos entregues pelo Relay.

## Auditoria sem novos SCF

Usar Python 3.12 com versões de results/Q01_AUDIT.json. No diretório raiz da branch, definir LAB como diretório de trabalho externo e PKG como a pasta descompactada do pacote P01 original. Descompactar os quatro ZIPs de evidência em "$LAB/raw" mantendo a árvore de diretórios. Verificar os hashes antes de abrir checkpoints. Não reutilizar arquivos de lock arquivados para um novo cálculo.

```bash
export NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
(cd "$LAB/raw" && sha256sum -c /caminho/para/Q01_SHA256SUMS.txt)
python qc/q01/test_q01.py
python -m unittest discover -s qc -p test_qc.py
```

Para regenerar tabelas em uma cópia descartável, executar analyze.py, audit.py e gates.py nessa ordem, com LAB e PKG exportados. audit.py compara o motor com o Git SC01. A coleta usa bytes dos arquivos originais. Uma extração que mude contagem de bytes, OS, BLAS ou versão pode mudar campos de diagnóstico. O estado de referência são os arquivos identificados por SHA-256 no manifesto.

## Reprodução nativa se necessária

Usar um LAB vazio e caminhos absolutos. No worktree da instalação P01, com cópia dos scripts e seeds de qc/q01, criar "$LAB/raw/initial" e executar jobs.py, baseline.py, reference.py e domain.py nessa ordem. No worktree Q01, mesmo LAB, executar qualify.py, solvent.py e angular.py. Os scripts usam os corpos main dos launchers com argv por operação, JIT compartilhado dentro de cada processo, parser real, --plan, entradas, locks, diretórios e checkpoints separados. As referências passam pela API do oráculo SC01 com relatório próprio. A otimização escalar de WT resolve a derivada radial em D3h por Brent e exige gradiente cartesiano total pequeno. A verificação eletrônica é separada. Os scripts de coleta são experimentais, sem retomada automática da campanha inteira. Não rodar em diretório já preenchido.

Os testes de instalação e sintéticos foram executados separadamente a partir do pacote verificado. initial/ registra o baseline, checks/ registra os testes na Q01 e o replay. Para reproduzi-los, usar as cópias em diretório temporário, engine/R12 primeiro no PYTHONPATH e o instalador disponível. As rotinas sintéticas do teste de integração cobrem interfaces legadas. Não houve IRC molecular. O arquivo checks/hess/updated.py conserva a nova expectativa contra alias.

Q01_RESULTS.csv usa E em Eh, g em Eh/bohr, rigid em Eh/(bohr √u) no centro ou máximo das sondas para ref/, cm1 assinado, h de certificação em bohr √u. A referência cartesiana usa h em bohr. O hash de geometria usa float64 little endian em bohr, ordem C. Protocol inclui o hash do código e pode diferir entre versões mesmo com parâmetros eletrônicos iguais. requests de R22 é reconstruído pelo fluxo do driver, dois pedidos centrais, os pares e a exportação final. scf_records inclui registros reutilizados. new_scf conta convergências novas. Para negative/disk o CSV separa a execução inicial da retomada. Entradas vazias indicam dado inaplicável ou indisponível. Q01_STEPS.csv discrimina passos por direção e Q01_COMPARISONS.json traz o transporte para a carta comum, constante de conversão harmonizada, projeções, erro de reciprocidade e controles de Richardson.
