# R30 / v0.27-rc1 — reproduzir
Copie esta pasta para um diretório de trabalho novo e escrevível. Não execute cálculos no diretório de instalação. A suíte em `research/stage5/r30/native_suite.py` recebe dois argumentos: raiz absoluta do motor e diretório novo contendo cópias dos inputs. Executa quatro tarefas e dois controles de orçamento no mesmo processo Python (JIT compartilhado). A suíte de energia `energy_suite.py` exige uma pasta sem resultados prévios; seus três casos são pendentes na qualificação RC1 (primeiro interrompido). Não declarar aprovação se a execução não termina.

```bash
/path/adts --version
/path/adts doctor
/path/adts contracttest
/path/adts NH3.inp --plan
/path/adts NH3.inp
/path/adts H2_opt.inp
/path/adts H2_opt.inp --resume
/path/adts audit H2_grid.inp --mode fd --output audit.json # deve recusar: orçamento 1
/path/adts qualify H2_grid.inp --displacements 0 --output qualify.json # deve recusar: orçamento 1
```
`water_d2.inp`, `water_lc.inp`, `water_gc2.inp`: casos de qualificação ainda não aprovados nesta revisão. Não confundir execução interrompida com falha física do método.
