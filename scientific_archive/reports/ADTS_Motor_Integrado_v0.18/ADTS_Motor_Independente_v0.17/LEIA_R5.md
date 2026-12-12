# ADTS v0.17 — execução independente
Python 3.13.5, NumPy/SciPy/Numba conforme requirements.txt. Não precisa de ORCA/Gaussian/xTB. Códigos anteriores permanecem disponíveis. Esta é uma versão experimental de pesquisa.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
export NUMBA_NUM_THREADS=4
python adts_r5.py --help
python adts_r5.py energy inputs/H2O.xyz --method pbe0 --basis sto-3g --grid 24 10 20 --output E.json
python adts_r5.py gradient inputs/H2O.xyz --method pbe0 --grid 24 10 20 --output g.json
python adts_r5.py stability inputs/H2O.xyz --method pbe0 --unrestricted --grid 24 10 20 --output stab.json
python adts_r5.py audit-solvent inputs/H2O.xyz --method pbe0 --dielectric 78.4 --surface-n 100 --output audit.json
```
Energia PBE0 Cholesky: `--eri chol`; gradientes usam denso. `--method lc-lda-pbec --omega .3` é modelo piloto, não LC-wPBE. `--unrestricted --multiplicity 2` para doublet, não garante convergência ou spin puro. `--exact-exchange .25` é PBE0 padrão, outras frações são PBEh diagnósticos. `--dispersion-s6 .75` habilita D2 com fator fornecido; `--area-gamma` em Eh/bohr² somente experimental, sem parâmetro padrão. Não se permite certificar TS em solução. `refine` apenas refina candidato local e classifica Hessiana nuclear, não descobre caminhos completos. Arquivo XYZ em angstrom; saída em bohr/Eh. Scripts de teste geram JSON/log; execute em cópia para não alterar arquivos históricos. `test_R5.py` foi interrompido após testes de energia, ver scripts separados. Não executar todos juntos sem avaliar recursos; compilação inicial Numba pode demorar.
