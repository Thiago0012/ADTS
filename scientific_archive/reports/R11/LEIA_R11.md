# ADTS v0.23 / R11 — execução experimental

O código novo é aditivo. Não substitui os executáveis R9/R10. Python 3.13, NumPy, SciPy, Numba, threadpoolctl; para a opção Lebedev, SciPy que disponibilize `scipy.integrate.lebedev_rule` (testado 1.17.0). Ambiente Linux. Sem ORCA, Gaussian ou xTB como backend obrigatório.

## Executar a partir da raiz do motor

```bash
python R11/run_r11.py R11/H2_native.inp --out H2_sp
python R11/run_r11.py R11/INT04_experimental.inp --structures R9/real_inputs/INT1.xyz R9/real_inputs/INT04.xyz --fixed-atom-order --out INT04_R11
```

O primeiro comando foi efetivamente executado. O segundo é input preparado, não um cálculo concluído; use recursos adequados. Para múltiplos mínimos adicione XYZ a `--structures`; `--memory` recebe sementes geométricas adicionais (mesma ordem de átomos). `--candidates` limita refinamentos por par (default 12), `--mesh` controla pontos da malha (default 13), `--max-pairs` limita pares; `--unrelaxed` é diagnóstico. `--resume` exige configuração e fontes idênticas e recupera avaliações E/g já verificadas. Não garante retomada exata do otimizador. O orçamento é de novas avaliações por execução. Um RUN.lock pode sobrar após encerramento abrupto; só remova depois de confirmar que não existe processo usando o diretório. Não use dois jobs no mesmo diretório.

Tipos `SP`, `ENGRAD`, `OPT`, `FREQ`, `OPTTS`, `CONNECT`, `OPTTS-CONNECT` no novo driver, apenas HF/PBE/PBE0 compactos. SP com `--structures` inicia rede. As modalidades não-SP do novo CLI não foram testadas ponta a ponta; os núcleos de otimização, classificação e rede foram testados separadamente. Freq de uma geometria não estacionária é diagnóstico, nunca prova TS. Em solvente a classificação é **nuclear na PES discretizada**, não certificação física completa. Estabilidade eletrônica, malha, base e conectividade ainda requerem auditoria. O formato `.inp` continua nativo do ADTS, não ORCA.

`%solvent`: `dielectric`, `surface_n`, `solver`, `surface_scheme fibonacci|antipodal|lebedev`, `surface_width` em bohr, `surface_gamma` em Eh/bohr² (zero padrão; não parametrizado), `radii_file` JSON com raios angstrom. Fibonacci permanece padrão. Não confundir com SMD. Lebedev aceita contagens discretas suportadas em `surface_r11.py` e requer SciPy recente. Para reproduzir R9 estritamente, use R9 original; R11 modifica a regularização do peso superficial suavemente.

Saídas: `.out`, `.json`, `.xyz`, `.grad` (ENGRAD), `.freq` (FREQ/OPTTS), `search.json`, `checkpoint`, `source`, `job.json`. Não são formatos binários ORCA/Gaussian. O registro de rede preserva candidatos inconclusivos e sementes pendentes. A ordenação de caminhos refere-se a gargalos eletrônicos encontrados, não taxas.

## Reproduzir testes
Execute no diretório `R11` com `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=2` (ajuste conforme máquina). `test_surface_r11.py`, `test_lebedev_r11.py`, `test_quantum_r11.py` (caro), `test_silicon_r11.py`, `test_mesh_r11.py`, `test_exploration_r11.py`, `test_network_r11.py`, `test_optimize_r11.py`, `test_fci_r11.py`. `test_real_r11.py` (NH3) foi interrompido; não use como resultado aprovado. Em reexecução, use diretório novo para outputs nativos ou remova os outputs do próprio teste de forma consciente. O FCI histórico tem restrição H e base mínima, não substitui o DFT.
