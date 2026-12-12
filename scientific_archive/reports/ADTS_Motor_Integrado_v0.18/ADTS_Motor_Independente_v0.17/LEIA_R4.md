# ADTS v0.16 — motor independente R4
O código e as opções v0.15 continuam disponíveis. Leia RELATORIO_R4.md antes de interpretar resultados. Novas opções são experimentais, não aceitam certificação de TS.

Ubuntu: `python3 -m venv .venv`, `source .venv/bin/activate`, `pip install -r requirements.txt`. Use `export OPENBLAS_NUM_THREADS=1` e `export NUMBA_NUM_THREADS=4` para reproduzir os testes de escala. Ambiente original Python 3.13.5.

```
python adts_r4.py --help
python adts_r4.py semi-energy inputs/H2O.xyz --output semi.json
python adts_r4.py stability inputs/H2O.xyz --basis sto-3g --eri chol --output estabilidade.json
python adts_r4.py smooth-energy inputs/H2O.xyz --surface-n 50 --output solvente.json
python adts_r4.py smooth-gradient inputs/H2O.xyz --grids 50 100 --budget 100 --output auditoria.json
```
A opção `--follow` em `stability` usa HF denso, calcula a Hessiana orbital explícita e tenta seguir um modo negativo; não escolhe estado físico automaticamente. `semi-energy` usa o ADTS-CNDO-G de valência, não as opções HF/DFT, e seus resultados não são comparáveis em energia absoluta a all-electron. `smooth-gradient` executa duas malhas e dois passos; pode ser caro, não certifica química em solução. Para o motor original use `python adts_el.py ...` conforme LEIA_R3.md. Nenhum motor externo é exigido. Não executar os arquivos com dados privados em sistemas públicos.
