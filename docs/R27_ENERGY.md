# ADTS R27-ENERGY / v0.39 interna — candidato experimental

14 dezembro 2026. Etapa 5 aberta. Base R24/v0.36 e 325 fontes anteriores preservadas. R25: troca LR direta; R26: Cholesky LR; R27: integração, qualificador, equivalência, piloto AE. 15 fontes novas (340 cumulativas); R22 e R24 conferidas byte a byte com os ZIPs originais. `adts` continua R22; selecionar `adts-r27` explicitamente. Não é release pública, distribuição Standalone ou qualificação de produção.

## Métodos
HF/PBE/PBE0/PBE-D2 delegam ao R24, com D3 opcional ainda indisponível e não validado. LC-LDAx/PBEc experimental usa troca de curto alcance LDA e correlação PBE históricas, 100% de troca exata LR com operador erf(omega*r)/r. Não é wB97X-D3 nem funcional novo parametrizado. R25 é referência direta limitada a 16 AOs; R26 integra matriz de Coulomb convencional, fatores LR independentes e gradiente analítico com adjunto de Cholesky para troca apenas. Reusa registros de Hermite; limite 40 AOs cartesianas s/p/d, singletos restritos em vácuo. Sem dispersão/solvente no LC; sem ancoragem de pivôs LR ao longo de trajetórias. Tolerância LR min(chol_tol,1e-10); o limite de resíduo não certifica o erro do gradiente. Fatores in-memory limitados, ainda não qualificados para 233 AOs. Um erro de compilação Numba por promoção de índice foi corrigido com conversão explícita int64; log preservado.

## Resultados executados
R24 angular com grade de produto versus nova auditoria, mesma rotação: OH- PBE0/6-31+G(d,p)-6d 9.51e-5 -> 1.762455e-6 Eh/bohr em 75/590; H2O GC2-590 1.16e-4 -> 9.038811e-6 em 100/1454; 75/590 GC2 falha 1.182721e-5. H2O vácuo 75/590 3.782567e-6. Comparação de uma rotação por protocolo; solvente continua fonte de ruído.

R25 LC direto, H2/H2O STO-3G 40/194: fechamento 0 e 1.42e-14 Eh, erro direcional máximo 5.80e-7 Eh/bohr, repetição idêntica. H2O erro angular 1.00745e-4 com grade econômica: reprovação, não omitir. R26 LC Cholesky versus R25 direto, H2/H2O: erro máximo de E 9.22e-11 Eh e gradiente 6.65e-11 Eh/bohr, erro direcional 2.34e-8 e 6.18e-9. Tempos aquecidos 0.10747 -> 0.10273 s H2, 0.64333 -> 0.50772 s H2O (uma amostra, sem garantia de escala).

R27 qualify: ferramenta amostral compara grades em geometria e rotações; opcionalmente deslocamentos. Para H2O PBE0 STO-3G uma rotação, nenhuma perturbação, referência 100/1454 aprovada, 75/590 reprovada por discrepância de gradiente 6.079e-6 >5e-6, 50/302 reprovada. Seleção por menor número de pontos entre protocolos aprovados; sem alteração automática do input ou da superfície durante busca. Não é qualificação universal. Custo preflight inclui avaliações adicionais.

R27 CLI LC ENGRAD H2O (7 AOs, 75/590): E=-74.53010642527643 Eh, 40.82255 s incluindo JIT, rank LR 24/28. Si(OH)4 (9 átomos, 33 AOs, 50/302): E=-580.4990659921758 Eh, 24.11843 s aquecido, pico RSS do processo 626.48047 MiB, 13 ciclos SCF, resíduo 1.42472e-9, rank LR 125/561, resíduo LR 9.79357e-11; fechamento 0. Diferença finita direcional h=5e-4 bohr: erro 3.30876e-8 Eh/bohr. Geometria de teste construída na R24, não otimizada, sem solvente. Não é mecanismo de condensação. R27 CLI NH3 HF/STO-3G OPTTS: index1_nuclear, 39 E/g, 30.72735 s incluindo JIT, E=-55.43766531021239 Eh, ||g||=1.2026973e-6, -1081.376828 cm-1. Não IRC.

## Equivalência entre superfícies
A partir dos TS R24 HF e PBE-D2 NH3, duas sementes deslocadas +/-0.5 ao longo do modo imaginário foram otimizadas por R22 com motor R24. Quatro mínimos certificados, 64 e 66 novas E/g por método. Barreira eletrônica HF 11.14110 e PBE-D2 13.02074 kcal/mol, diferença 1.87963. RMSD TS 0.018816 A; sobreposição do modo ponderado por massas 0.999999999995; RMSD mínimos correspondentes 0.060790 A. Ordem nuclear fixa, rotação própria, correspondência por ambas as permutações de sinal. Mínimos deslocados não provam IRC. NH3 tem extremos equivalentes sob permutações de H; distinção é de núcleos rotulados. Sem generalização automática.

## ADTS-AE piloto
Modelo radial diferenciável de pares, corte quíntico suave, ajuste ridge a diferenças relativas e gradientes com escalas separadas; parâmetros fixos e rejeição de pares não treinados. Seis geometrias H2, PBE como base e PBE0 referência nativa, 4 treino/2 interpolação dentro da mesma família. Erro relativo em 1.55 e 1.95 bohr: 0.66263 -> 0.00342 e 2.88548 -> 0.00705 kcal/mol; erro de gradiente máximo 0.010067 -> 2.6345e-5 Eh/bohr. Derivada da correção testada. Não é conjunto independente, não é validação química, não há coeficientes para sistemas gerais. AE não ativada no driver.

## Uso e reprodução
Extraia o overlay cumulativo em cópia da R22 original; confira `sha256sum -c R27_OVERLAY_SHA256SUMS`. Python 3.13, NumPy 2.3.5, SciPy 1.17.0, Numba 0.65.1. Execute em pasta nova; não reutilize checkpoints de outra revisão.

```
./adts-r27 --version
./adts-r27 examples/R27_ENERGY/lc_water.inp
./adts-r27 examples/R27_ENERGY/lc_silicic.inp
./adts-r27 examples/R27_ENERGY/nh3_r27.inp
./adts-r27 qualify examples/R27_ENERGY/water_preflight.inp --output qualificacao.json
```

Para reproduzir exatamente o preflight piloto: `--rotations 1 --displacements 0`. Use `ADTS_SOURCE` com a raiz da fonte e variáveis de saída ADTS_ANGULAR_RESULTS, ADTS_LC_RESULTS, ADTS_CHOL_RESULTS, ADTS_TRANSFER_RESULTS, ADTS_AE_RESULTS para os scripts em research/stage5/r27. Transferência usa `ADTS_R24_EVIDENCE` (pastas cli/ e transfer/ do pacote de evidências anterior). O teste FD de silicato usa `ADTS_R27_EVIDENCE` com a pasta de evidências R27 extraída, incluindo cli/lc_silicic.inp e summary. CLI driver auxiliar registra execução serial original; adapte caminhos locais.

## Pendências
D3 real indisponível; nenhuma implementação de D4, wB97X-D3 ou AE generalizável. LC rotacional em grade econômica falhou na água; falta qualificação ampliada com outras orientações, bases, cargas, camada aberta, solvente, âncoras LR e validação externa. Silicato monomérico em STO-3G/vácuo não demonstra Rota C PBE0/233 AOs/água, BFE, IRC, escala NPAD ou exatidão química. Etapa 5 segue aberta. O manual LaTeX original R22 foi preservado; documentação desta revisão é separada. Não confundir R27/v0.39 interna com versão pública 0.27 prevista.
