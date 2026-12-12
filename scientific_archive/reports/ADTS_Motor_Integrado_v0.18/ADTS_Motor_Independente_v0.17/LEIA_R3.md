# ADTS R3 — motor eletrônico independente, v0.15 (protótipo científico)

O motor implementa diretamente integrais gaussianas, RHF/UHF, MP2 restrito, LDA/PBE restritos e uma interface para o refinador B03. Não chama ORCA, Gaussian, xTB, PySCF ou outro executável de química quântica. Python, NumPy, SciPy e Numba são dependências matemáticas, não avaliadores eletrônicos externos. Os códigos anteriores permanecem no arquivo cumulativo. O FCI histórico para H está em `r2_reference.py`.

## Executar no Ubuntu

Extraia o ZIP. Entre na pasta `08_motor_eletronico_R3` (ou na raiz do pacote independente). Crie um ambiente virtual separado:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
export NUMBA_NUM_THREADS=4
python adts_el.py --help
python adts_el.py energy inputs/H2O.xyz --method hf --basis sto-3g --output agua_energia.json
python adts_el.py gradient inputs/H2O.xyz --output agua_gradiente.json
python adts_el.py refine inputs/NH3_seed.xyz --output amonia_sela.json
```

Ambiente efetivamente testado: Python 3.13.5; Ubuntu do usuário pode usar outra versão, nesse caso verifique a disponibilidade das dependências. A compilação JIT inicial demora; os comandos não exigem ORCA. `gradient` e `refine` foram executados no ambiente de desenvolvimento. `refine` recebe **uma semente**, não é uma busca global, e exige verificação da conectividade. Os resultados do benchmark NH3 não equivalem a otimização em solução. O arquivo `adaptive_nh3.py` exercita o GP em carta de simetria pré-definida, concluído nesta etapa, não uma exploração molecular geral.

## Sistema aniônico real (cálculo de energia, não TS)

```bash
python adts_el.py energy inputs/01_TS1_C_Forward_OptFreq.xyz \
  --charge -1 --multiplicity 1 --method hf --basis sto-3g \
  --output rota_c_rc.json
```

Métodos disponíveis: `hf`, `mp2`, `lda`, `pbe`. Bases: `sto-3g`, `6-31g`, `6-31g(d,p)-6d`, `6-31+g(d,p)-6d`. He somente STO-3G; demais elementos conforme `basis_data.py`. Funções d cartesianas, não d esféricas. `--eri chol` para decomposição de Cholesky experimental; parâmetros e limites estão no código. Não há ωB97X-D3/SMD nesta versão. Gradientes HF analíticos apenas s/p com backend denso; outros métodos usam diferenças finitas. Hessiana nuclear por diferenças finitas. MP2, PBE e LDA restritos a singletos de camada fechada. Atenção à estabilidade SCF, estados eletrônicos, ânions e dissociação; o motor não certifica automaticamente o estado fundamental.

A opção `--dielectric 78.4 --surface-n 200` em `energy` usa modelo eletrostático experimental, **não SMD**, sem cavitação/dispersão ou gradientes de cavidade. O código bloqueia gradientes e Hessianas com esse modelo. Não usar as energias como resultados de produção; há dependência da discretização demonstrada nos testes. `--budget` limita chamadas SCF do comando, não o tempo real. Um retorno inconclusivo sai com código 2, não cria TS confirmado.

## Reproduzir experimentos

Cada script grava JSON e/ou log no diretório corrente. Execute a partir da pasta do motor, preferencialmente numa cópia para preservar os dados originais. `smoke.py`, `validate.py`, `polar.py` (PBE interrompido no experimento original), `gradtest.py`, `choltest.py`, `extra.py`, `real.py`, `real_pbe.py`, `solvent_test.py`, `regress.py`, `adaptive_nh3.py`. As geometrias Rota C são privadas, provenientes do arquivo do usuário; SHA-256 em `real.json`.
