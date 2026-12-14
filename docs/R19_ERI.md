# ADTS v0.31 — R19-ERI | Etapa 3, candidato de desenvolvimento

## Escopo
Preserva HF, PBE, PBE0, SCF R18, grade DFT, ADTS-SOLV R16 e busca nuclear anterior. Não é validação de mecanismos ou de produção. O núcleo novo é restrito a AOs cartesianas s/p/d; SP de maior momento angular recorre ao caminho legado. Não foi introduzido novo screening, alteração de tolerância, RI ou dependência de motor externo.

## Implementação
- `eri_kernel_r19.py`: coeficientes unidimensionais de Hermite por par primitivo, incluindo derivadas de ambos os centros. Convolução absorve o sinal (-1)^j do segundo par. Um mesmo auxiliar Coulomb R(t,u,v) e vetor de Boys é usado para todas as derivadas do quarteto. Quarta derivada por invariância translacional; redução por pivô sem races, ordem fixa na soma dos pivôs. Dados compartilhados com as colunas de Cholesky.
- `packed_eri_r19.py`: preparação paralela de S/h; colunas por convolução; mantém seleção incremental de pivôs, limiar residual e armazenamento em disco. K alfa é reutilizada para beta somente se as densidades são exatamente iguais. Nenhuma aproximação de spin nova.
- `gradient_r19.py`: conserva adjunto reverso de Cholesky da R12, Pulay, XC e solvente. Gradiente separado em one-body+Pulay+nuclear, two-body, XC, solvente. Registra força resultante, torque, rank, resíduo e tolerância; não projeta artificialmente os erros para zero.
- `adjoint_r19.py`: alternativa experimental de projeção interna, não usada pelo executável padrão. Para C=M[:,p], W=M[p,p], M~ = C W^-1 C^T. Com L em linhas, R=L[:,p], C^T=R^T L, W=R^T R. Dada a derivada G=dE/dL=2LH para H simétrico, U=R^-1G, K=R^-1L e Wbar=-1/2 U K^T (simetrizada). A derivada de W é acumulada nas colunas p de U. Equivalente em perturbações simétricas a pivôs fixos. Testada em matrizes SPD sintéticas, ainda sem qualificação de condicionamento para rank 3339.
- `derivative_audit_r19.py`: teste direcional de E/g e produto Hessiana-vetor em h e h/2, sem alterar o otimizador nem certificar índice de sela.

## Evidências
Todos os testes listados em R19_validation foram executados com Numba real. `kernel.log`: Si–O, 42 AOs; diferença gradiente 8.33e-17 Eh/bohr; 5.52x (1 thread), 5.21x (4 threads). `benchmark.log`: 17 átomos Rota C, 233 AOs, 5 pivôs e adjuntos sintéticos, erro 3.90e-18; 35.77 vs 3.80 s (1 thread), 33.73 vs 4.01 s (4 threads). O último ensaio teve concorrência com outros testes locais; não é um benchmark de escalabilidade. Coluna amostral 1.80x em uma thread. J/K 64 fatores sintéticos: igualdade bit a bit, 1.79x para spin idêntico; nenhum ganho demonstrado para spin diferente. A amostra não prevê o tempo de um ENGRAD integral.
`integrated.log`: regressão H2/HF/STO-3G, OH-/PBE0/6-31+G(d,p)-6d com água (74 pontos), SiH4/HF/STO-3G. Energia máxima 5.68e-14 Eh; erro máximo gradiente 1.30e-14 Eh/bohr. Diferenças finitas direcionais abaixo de 2.53e-7 Eh/bohr com h=0.001, inclusive em casos com pivôs diferentes. Tempos incluem JIT e não são benchmarks totais controlados.
`quality.log`: OH-/HF/6-31+G(d,p)-6d: matriz direta 300 pares, rank 217, resíduo máximo 9.44e-10 (tol 1e-9), J e K concordam em 9.82e-10 e 6.26e-10 Eh. Varredura de tolerância versus 1e-11; 1e-9 preservado. HVP em h=0.001 e 0.0005: discrepância 3.11e-6 Eh/bohr²; não equivale a uma Hessiana completa nem a prova de TS.
`adjoint.log`: comparação sintética da projeção interna com adjunto reverso e diferenças finitas; máximo erro FD 6.49e-13 no caso n=900/rank=100. Não ativada por padrão.
`H2O.out`: PBE0/STO-3G, GridLebedev, água GC1, SCF/gradiente concluídos pelo launcher fonte. Energia -75.25484827486932 Eh; gradiente resultante ~7.60e-15 Eh/bohr; torque residual y=2.10e-4 Eh, alerta de invariância angular global ainda não qualificada. O modelo de solvente GC1 permanece inalterado.

## Limitações e próximos critérios
A decomposição é diferenciada localmente com pivôs fixos; mudanças discretas de rank/pivôs podem introduzir ruído. O limiar de ERI não fornece automaticamente limite para erro de gradiente ou Hessiana. Qualificar curvas reais, tolerância em regiões reativas, estabilidade eletrônica e solvente/grade. Acelerar adjunto reverso (condicionamento da projeção interna e BLAS), equilibrar trabalho por blocos e medir J/K e gradiente completo no NPAD com 4/8/16/32 threads, mesmo nó e protocolo. Screening derivativo com orçamento verificável só depois de validação. Não há PySCF/ORCA disponíveis neste ambiente. Nenhum teste ENGRAD completo de 233 AOs ou busca Rota C foi concluído. R18 continua referência; não publicar automaticamente.

## Referências
Aquilante, Lindh & Pedersen, JCP 129, 034106 (2008), DOI 10.1063/1.2955755. Henkelman, Jóhannesson & Jónsson, Methods for Finding Saddle Points (2000). Quapp et al., J Comput Chem 19, 1087–1100 (1998). Ásgeirsson & Jónsson, Exploring Potential Energy Surfaces with Saddle Point Searches. Asadi et al., arXiv:2409.04470 (2024; preprint geral de otimização, não valida ERIs).

## Uso
`./adts --version`; `./adts eritest`; `./adts Rota_C_R19_ENGRAD.inp --plan`. O input continua compatível com R18. Execute em pasta nova: os checkpoints R18 são incompatíveis com a identidade de código da R19. Para comparar no NPAD, use o mesmo arquivo de geometria, grade, solvente, recursos, tolerância e método em ambos os executáveis.

## Distribuição verificada
A atualização cumulativa foi aplicada a uma cópia verificada da R14. O runtime privado executou HF/STO-3G ENGRAD de H2 até `ADTS TERMINATED NORMALLY`. A Rota C passou pelo `--plan` (233 AOs, 87564 pares primitivos); a memória efetiva local não representa a alocação NPAD. Os 251 arquivos Python históricos da R18 foram preservados byte a byte; 15 novos scripts/módulos.
