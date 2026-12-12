# ADTS v0.18 — execução local (experimental)
O diretório `ADTS_Motor_Independente_v0.17` é o motor preservado. Instale suas dependências em ambiente separado. Não precisa de ORCA/Gaussian/xTB. Python 3.13.5 no ambiente de testes; NPAD não verificado.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r ADTS_Motor_Independente_v0.17/requirements.txt
export OPENBLAS_NUM_THREADS=1
export NUMBA_NUM_THREADS=4
python test_semi.py
python replay_r6.py
```
Os scripts históricos que usam caminhos `/mnt/data` são registros de reprodução original; `replay_r6.py` usa as geometrias incluídas. Execute em cópia para preservar resultados. Para outra reação, forneça XYZ em Å com mesma ordem de átomos, carga e multiplicidade explícitas:

```bash
python screen_cli_r6.py RC.xyz PC.xyz --charge -1 --multiplicity 1 --accept-fixed-atom-order --out triagem --memory tentativas/*.xyz
python discovery_r6.py RC.xyz PC.xyz --charge -1 --multiplicity 1 --accept-fixed-atom-order --out exploracao --images 9 --maxiter 100 --maxref 30 --budget 10000 --memory tentativas/*.xyz
python reevaluate_r6.py triagem/*/guess.xyz --charge -1 --multiplicity 1 --basis sto-3g --method pbe0 --grid 24 10 20 --out energies.json
```
A última configuração reproduz o nível piloto gasoso, **não** uma recomendação de precisão para silicatos; para base maior/solvente consulte instruções v0.17, proteções de memória e testes de convergência. A reavaliação PBE0 de uma proposta nova não terminou no ambiente de teste. O checkpoint guarda cada geometria terminada e permite reiniciar o comando com o mesmo protocolo. Não misture energias entre protocolos. `--orca-export` gera templates específicos da rota Si/O/H (não uma configuração universal). Nenhum candidato foi certificado como TS pela R6. Não usar os outputs para publicar barreiras ou afirmar mecanismos sem validação. Não são scripts SLURM submetidos. Relatório contém os limites.
