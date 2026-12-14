# ADTS-SOLV GC1 | revisão R15-SOLV (v0.27, candidato de desenvolvimento)

## Escopo e contrato

Esta revisão desenvolve **somente a solvatação**. Preserva a superfície energética, as bases cartesianas, o HF/PBE/PBE0, o SCF, o Cholesky, a grade DFT, a otimização e a busca do R14. O modelo é um contínuo de condutor gaussiano suavizado, escalado por um fator dielétrico: **não é SMD, CPCM ou COSMO parametrizado**. Não há ajuste de energias experimentais nesta revisão. A designação GC1 identifica a formulação que já existia, não uma descoberta física nova.

- `solvent_r15.py`: perfil, estado de reação, energia, potencial AO e decomposição do gradiente explícito.
- `solv_kernel_r15.py`: núcleo eletrônico analítico, paralelo e com reuso de coeficientes de Hermite.
- `engine_r15.py`: cópia da implementação SCF R12 com **apenas** a troca do tipo de campo do solvente.
- `gradient_r15.py`: integra o gradiente explícito GC1; conserva os demais termos R14.
- `input_r15.py`, `oracle_r15.py`, `run_r15.py`, `report_r15.py`, `doctor_r15.py`: integração e identidade de revisão.

O código R14 permanece disponível para comparação. Não usar checkpoints R14 no R15. `ReactionState` contém potencial, cargas e resíduo para uma cavidade e densidade determinadas. `SolvationField.compute(D)` fornece `(energia_Eh, matriz_Fock_Eh, metadados)`. `reaction_state(D)` reutiliza a solução **somente se a densidade for idêntica, na mesma instância da cavidade**; ao mudar a geometria, a instância é nova. `explicit_gradient(..., return_components=True)` fornece a contribuição nuclear explícita e cinco componentes. Unidades internas: bohr, hartree e Eh/bohr. A densidade D é a soma das densidades de spin, simétrica na base AO.

## Formulação física preservada

Seja f = 1 - 1/epsilon, v = V_n + W d, em que d é a densidade triangular empacotada com o fator 2 fora da diagonal; W contém integrais do potencial eletrônico (sinal negativo) com cargas gaussianas normalizadas nos pontos da superfície. A matriz simétrica A tem elementos de interação entre gaussianas de larguras s_i e s_j, erf(r_ij / sqrt(2(s_i²+s_j²)))/r_ij. Na diagonal, o núcleo é corrigido pela normalização de esfera e pela exposição suavizada w_i. A exposição tem piso 1e-10; as larguras, raios e a normalização são as mesmas de R14. O estado é definido por A q = -f v.

A energia estacionária eletrostática é E_pol = (1/2) v^T q, e o potencial eletrônico de reação é W^T q (expandido em matriz AO). A energia total de solvatação é E_pol + E_area. A contribuição de área é opcional, não calibrada; no perfil padrão é zero. Para f>0, escrevendo a energia variacional F(q)=v^T q + q^T A q/(2f), sua derivada explícita a q estacionário é

    dE_solv/dR = q^T dv/dR + q^T (dA/dR) q/(2f) + dE_area/dR.

A primeira parcela tem contribuições eletrônica (derivadas das AOs e movimento dos pontos) e nuclear. A segunda tem interações entre pontos e derivada da exposição. A última é o termo de área. Para f=0 retorna-se somente o termo de área. O gradiente molecular completo continua contendo as contribuições de Pulay e demais termos do driver; o gradiente explícito do campo não é a derivada total isolada da energia autoconsistente.

### Redução de custo

Para um par gaussiano primitivo a,b de centros A,B, os coeficientes Hermite por eixo são preparados uma vez por geometria e densidade (independentes da posição superficial). Os coeficientes de derivada seguem a identidade exata d/dA_x G_l = 2a G_(l+1) - l G_(l-1), analogamente em B. Para cada ponto, o expoente efetivo a_eff = (a+b) beta/(a+b+beta), beta=1/(2 s²), a sequência de Boys até a ordem l_a+l_b+1 e os termos de Coulomb Hermite são reutilizados nas seis derivadas. O prefator da integral é -2 pi/(a+b) sqrt(beta/(a+b+beta)). Não há novos limiares de corte ou fastmath. Conserva-se a triagem R14 |q D_ij (2-delta_ij)| < 1e-20.

O laço sobre pontos superficiais usa prange. Cada ponto acumula num vetor próprio de dimensão 3N. A redução é efetuada na ordem dos pontos após cada bloco, evitando escritas concorrentes. O armazenamento dos intermediários é linear no número de pares primitivos e o de gradiente é limitado pelo bloco. O plano informa um limite conservador do workspace local; não é uma garantia de RSS total (JIT, BLAS, page cache, outras fases). A construção da cavidade e das integrais W ainda usa R14 e não foi reescrita. O SCF não recebeu alterações numéricas.

## Interface de input

```
! PBE0 6-31+G(d,p)-6d ADTSSEARCH ADTS-SOLV(Water)
```

A sintaxe é aditiva e não distingue maiúsculas/minúsculas. O cabeçalho ainda exige METHOD BASIS TASK; a base -6d explicita a convenção cartesiana. Sem palavra-chave de solvente e sem %solvent, o cálculo permanece em vácuo. A palavra-chave não altera a tarefa ou o método eletrônico. Para água, o perfil GC1 `water-gc1-2026.1` é:

| Parâmetro | Valor |
|---|---|
| epsilon | 78.4 |
| pontos por átomo | 200 |
| quadratura | Fibonacci |
| largura de exposição | 0.25 bohr |
| piso da exposição | 1e-10 |
| gamma de área | 0 Eh/bohr² |
| solver | auto (dense/CG) |
| tolerância relativa do resíduo | 1e-10, com piso absoluto 1e-10 |
| raios H, O, Si | 1.20, 1.52, 2.10 Å |

Os raios são a tabela piloto histórica do ADTS, não os raios SMD. Outros elementos só podem usar raios presentes na tabela ou um arquivo explícito de raios. Não se presume cobertura de todos os elementos. O perfil resolve exatamente os valores usados no input Rota C anterior. Não confundir 200 pontos por átomo com 200 pontos totais.

Para pesquisa avançada, `%solvent` ainda permite substituir `surface_n`, `surface_scheme`, `surface_width`, `surface_gamma`, `solver`, `radii_file`. O perfil é marcado como customizado. A declaração `ADTS-SOLV(Water)` combinada com `model`, `solvent` ou `dielectric` no bloco é rejeitada, assim como um solvente desconhecido. Inputs legados `%solvent model ADTS / solvent water` continuam suportados. Solventes adicionais serão introduzidos somente após definição explícita de parâmetros e validação. SMD não é um alias.

O `.out` contém `ADTS-SOLV | RESOLVED MODEL PARAMETERS`, o solvente efetivo, os raios, a discretização, a precisão, eventos de progresso do gradiente eletrônico, normas dos cinco componentes e o tempo da fase. Os componentes explícitos completos ficam no registro eletrônico do checkpoint (Eh/bohr). `--plan` inclui a configuração de solvatação e o workspace adicional. `--resume` requer input e build idênticos.

## Testes e limitações

`R12/test_solv_r15.py` usa Numba real, comparação com o R14, diferenças finitas da energia do campo a densidade fixa, s/p/d, dense e CG, verificação de invariância por translação e independência de threads, H2O autoconsistente PBE0/STO-3G e amostra de 24 pontos da Rota C (233 funções, densidade simétrica e cargas sintéticas, **não** uma avaliação física completa da Rota C). A amostra usa a geometria e base originais, com semente 1729. Resultados e tempos em `R15_validation/`. Tempo de execução de H2O inclui JIT frio/quente e não deve ser utilizado como speedup. O speedup de amostra exclui compilação (kernels aquecidos), inclui preparação de intermediários no R15 e não mede o SCF, a cavidade, a construção de W ou o gradiente molecular total.

Sem certificação externa: ainda faltam avaliação convergida completa de Rota C, escala em 8/16/32 threads no mesmo nó, convergência de discretização e rotação, calibração de raios e contribuições não polares frente a dados experimentais. O perfil Water é um padrão reprodutível, **não** uma parametrização universal. Não se declara paridade com SMD. A busca de selas, o otimizador, a Hessiana, o SCF e os funcionais ainda apresentam as limitações R14 e serão tratados em outras etapas. R15-SOLV é um candidato de módulo, não uma versão final validada do ADTS-BFE.
