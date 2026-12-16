# ADTS R31.2-ERI — candidato de desempenho

Pacote integrado R30 + R31.1 QC + R31.2, com o launcher R30 preservado como padrão. Instale em pasta nova. A R31.2 não exige mudanças nos inputs.

```bash
sha256sum -c MANIFESTO_R312_SHA256.txt
cd engine
bash instalar.sh
./adts-r312 --version
./adts-r312 doctor
./adts-r312 calculo.inp --plan
./adts-r312 calculo.inp
```

Não misture checkpoints entre o launcher `adts` e `adts-r312`. Para comparar os resultados de referência:

```bash
cd ..
python3 qc/test_qc.py
python3 qc/run.py --engine engine --launcher adts-r312 --cases nh3_ts sn2_hf --output qc_runs/r312
```

A execução de `qc/run.py` requer Python com NumPy. O candidato ainda não é uma release estável nem uma distribuição standalone. Ver `docs/R31_2_ERI.md` e `qc/README.md`. O comando `eritest` é a bateria histórica R20; para o núcleo R31.2 use `./adts-r312 perftest kernel /tmp/kernel.json 3` e `python R12/test_r312.py /tmp/integration.json ../qc/inputs/sn2_search.inp`. O teste molecular `perftest sn2` é mais demorado e deve ser realizado sem campanhas concorrentes. Os manifestos de revisões históricas são conservados como documentação daquelas versões, não como verificação do pacote atual. Use MANIFESTO_R312_SHA256.txt.
