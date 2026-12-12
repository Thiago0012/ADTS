# ADTS v0.19 — motor independente e formato de trabalhos nativo

Protótipo científico, não substituto validado de um programa de produção. O diretório `R7` é o módulo novo; `ADTS_Motor_Integrado_v0.18` é a dependência histórica própria, preservada. Não necessita ORCA, Gaussian ou xTB para calcular. Bibliotecas numéricas: NumPy, SciPy, Numba, threadpoolctl. O código foi executado em Python 3.13.5. Instalação no Ubuntu/NPAD ainda deve ser confirmada no ambiente de destino.

## Instalação e primeira execução

```bash
cd ADTS_Motor_Integrado_v0.19
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
export NUMBA_NUM_THREADS=8
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python R7/adts.py R7/examples/agua.inp --out trabalhos/agua
python R7/adts.py R7/examples/amonia.inp --out trabalhos/amonia
python R7/network_r7.py trabalhos/amonia/amonia.json --out trabalhos/rede_amonia
```

Use diretórios novos. Os exemplos amônia/água são pequenos. `amonia.inp` usa HF/STO-3G e derivadas analíticas do motor histórico, em gás; é um teste de integração, não precisão universal. O cálculo de rede utiliza relaxamentos dos dois lados da sela, não IRC certificado. O teste arquivado de amônia foi executado antes das últimas adições de parsing e cobertura de bases; o resultado é histórico dentro desta revisão, com hash de código e input no job.json. As regressões finais de energia e retomada foram testadas depois das alterações de parsing.

## Formato .inp nativo

A primeira linha contém exatamente método, base, tarefa. O formato é inspirado na convenção de input do ORCA, mas NÃO aceita arbitrariamente inputs ORCA/Gaussian. `#` inicia comentário. Blocos de configuração têm uma chave e um valor por linha, terminando em `end`. Coordenadas de entrada XYZ em angstrom. Caminhos são relativos ao input.

```text
! PBE0 6-31+G(d,p)-6d SP
%resources
  memory_mib 8192
  threads 8
  budget 1
  block 256
end
%grid
  grid 45,14,28
end
%solvent
  dielectric 78.4
  surface_n 200
  solver auto
end
* xyzfile -1 1 C_TS2_R.xyz
```

Operações: `SP` energia, `ENGRAD` energia/gradiente, `FREQ` Hessiana numérica e frequências se massas disponíveis, `OPT` otimização local, `OPTTS` refinamento local, `CONNECT` relaxamento nos dois sentidos de uma sela já estacionária, `OPTTS-CONNECT` combinação, `PLAN` planejamento sem cálculo eletrônico. `OPTTS` não é um localizador global. `CONNECT` não é IRC; a conectividade em solvente continua bloqueada. `backend packed` (padrão) usa as novas integrais compactas, HF/LDA/PBE/PBE0; gradientes nesse backend são diferenças finitas de energia. `backend legacy` seleciona explicitamente a implementação histórica com derivadas analíticas HF s/p ou PBE/PBE0/LC, ou diferenças finitas quando necessário; há limites anteriores de armazenamento. MP2 e LC-LDAx/PBEc continuam no backend legacy. `backend semi` + `! CNDO-G VALENCE ...` usa o modelo aproximado de exploração, não energia de referência. O modelo de solvente é eletrostático suave, não SMD. A correção D2 é opcional por `dispersion_s6` no bloco `%method`. A troca exata em `%scf ax` é 0.25 por padrão; outro valor representa um híbrido PBEh, não o PBE0 canônico.

Configurações aceitas em `%resources`: memory_mib (total estimado do trabalho, não por processo), threads, budget (novas avaliações por execução), block. `%scf`: maxiter, chol_tol, ax, omega, unrestricted true/false. `%grid`: grid (três inteiros separados por vírgula). `%geom`: geom_maxiter, gtol, ctol, fd_step, hess_step, branch_step, branch_maxiter, branch_displacement, masses_file. `%method`: backend, basis_file, dispersion_s6. `%solvent`: dielectric, surface_n, solver auto/dense/cg, radii_file. `masses_file` é JSON com massas em amu na ordem atômica (ex. [15.994915,1.007825,1.007825]); `radii_file` é um dicionário JSON explícito de raios em angstrom por elemento, apenas para packed com solvente. Não use raios arbitrários para validar energias de hidratação.

Para uma base externa, obtenha o JSON original do Basis Set Exchange (https://www.basissetexchange.org/) e use:

```text
! HF custom SP
%method
  backend packed
  basis_file "base_publicada.json"
end
* xyzfile 0 1 estrutura.xyz
```

O leitor aceita contrações gaussianas s/p/d/f/g cartesianas; as representações de bases publicadas para harmônicos esféricos não são automaticamente equivalentes às cartesianas. Verifica e registra os elementos aceitos/rejeitados e o hash SHA-256. ECPs, spin-orbit, relatividade e momento angular acima de g não estão implementados. Gradientes analíticos legacy não usam bases externas; solvente com f/g fica bloqueado. A biblioteca STO-3G incorporada cobre H–Ar (18 elementos); outras bases internas mantêm sua cobertura histórica. Reconhecimento lexical dos 118 símbolos não equivale a suporte científico integral. Para bases externas e elementos sem massa ou raio interno, especifique os dados físicos aplicáveis.

## Arquivos de saída e retomada

`job.json`: configurações e identidade de protocolo, fontes e hashes de código; `source/`: cópias dos arquivos originais; `<nome>.out`: registro textual das avaliações, energias, resíduos de auditoria de Hessiana, estados e falhas; `<nome>.json`: resultado completo com unidades e status; `<nome>.input.xyz`: geometria de entrada; `<nome>.xyz`: geometria final se conclusão disponível; `<nome>.grad`: gradiente cartesiano Eh/bohr; `<nome>.hess`: Hessiana cartesiana Eh/bohr²; `<nome>.freq`: frequências harmônicas cm^-1, se massas disponíveis; `evaluations.trj.xyz`: geometrias avaliadas (incluindo diferenças finitas, NÃO trajetória de otimização aceita); `<nome>.branch*.trj.xyz`: pontos aceitos na descida de cada ramo, seguido de relaxamento local reportado no JSON; `checkpoint/*.json`: resultados reutilizáveis de geometria exata, com checksum; `scratch/`: temporários; `error.traceback.txt`: falhas. Os formatos grad/hess são próprios do ADTS, não nativos ORCA. Não há arquivo GBW/CHK, orbital viewer ou compatibilidade automática com Chemcraft. Não é checkpoint integral da trajetória nem da densidade SCF; a retomada reexecuta o algoritmo e reutiliza avaliações concluídas.

```bash
python R7/adts.py R7/examples/agua.inp --out trabalhos/agua --resume
```

O input, arquivos auxiliares, configurações e código devem permanecer exatamente iguais. Alterações são rejeitadas. A trava RUN.lock evita execução concorrente na mesma pasta; se um processo foi morto, confirme que realmente terminou antes de remover a trava residual. Nunca execute dois jobs no mesmo diretório. A memória solicitada é limitada à fração de recursos disponíveis em execução; PLAN pode simular a memória de uma máquina maior. As estimativas são guardas conservadoras locais, não um limite global exato de RSS. O armazenamento de potenciais de solvente usa disco temporário mapeado; os fatores ERI continuam em memória. A cavidade iterativa reduz armazenamento, mas custa O(M²) por produto; ainda falta acelerar e distribuir.

## Preparar candidatos e montar mecanismos

```bash
python R7/prepare_r7.py R7/examples/routes/C_TS2_R.xyz R7/examples/routes/C_TS2_P.xyz \
  --charge -1 --multiplicity 1 --fixed-atom-order \
  --memory ADTS_Motor_Integrado_v0.18/portfolio_sources/C_TS2/irc_memory_gap17.xyz \
  --dielectric 78.4 --out trabalhos/lote_C_TS2
```

A preparação gera uma carteira de candidatos, faz triagem CNDO-G se disponível e preserva diversidade. O teste C_TS2 produziu cinco jobs SP com memória. Nenhum foi certificado como TS. O arquivo `jobs.list` contém caminhos relativos ao lote; `batch.json` registra a origem e os hashes. Geometrias de memória são opcionais, mas a ordem atômica explícita é obrigatória. Um conjunto de candidatos pode depois ser refinado e cada sela de primeira ordem pode gerar dois mínimos. Use `network_r7.py` apenas com JSON de trabalhos `CONNECT` ou `OPTTS-CONNECT` completos, no mesmo protocolo/ordem. Critérios iniciais para fundir mínimos: RMSD alinhado <=0.03 Å, maior deslocamento <=0.08 Å, diferença energética <=0.10 kcal/mol; agrupamento exige compatibilidade com todos os membros. TS duplicados por geometria/energia não são contados novamente; arestas paralelas distintas são preservadas. O grafo é provisório, nuclear, não IRC, não certificado para estabilidade eletrônica. O perfil minimax eletrônico não é cinética nem ΔG.

## NPAD

`R7/npad_example.sh` é modelo SLURM, não foi submetido nem validado no NPAD. Confirme partição, conta, tempo e memória permitidos. Ajuste ambiente/venv antes de submeter. Exemplo:

```bash
export ADTS_ROOT="$PWD"
sbatch R7/npad_example.sh "$PWD/R7/examples/routes/C_TS2_R_water.inp" "$PWD/trabalhos/C_TS2_R_water"
```

Há 24 inputs SP (12 geometrias fixas, gás/água) e 12 PLAN para as rotas C/P14, além de quatro candidatos semiempíricos. Os inputs com base polarizada/difusa NÃO foram executados integralmente; o diagnóstico concluído dos TS2 usou PBE0/STO-3G em quatro geometrias fixas com o novo solvente bloqueado em 200 pontos/átomo. A diferença em relação à referência ainda é grande. Os novos casos não devem ser tratados como resultados finais para a pesquisa.
