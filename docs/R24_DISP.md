# ADTS R24-DISP / v0.36 experimental — Etapa 5

14 dezembro 2026. Base R22-MATH v0.34 e R23-ENERGY v0.35 preservadas. Esta revisão é um overlay de código-fonte cumulativo, não uma distribuição Standalone nem uma release pública. O executável `adts` continua R22; `adts-r23` e `adts-r24` selecionam as revisões experimentais. 309 fontes R22 e sete fontes R23 conferidas byte a byte contra os ZIPs originais; nove fontes Python novas no motor R24 (325 cumulativas, sem contar protótipos externos de pesquisa).

## Contrato energético e dispersão

A energia base e o gradiente são obtidos pelo motor nativo R23. Para uma correção dependente apenas da geometria, E = E_SCF + E_disp e g = g_SCF + g_disp; a correção não modifica a Fock, não exige outro SCF e não entra em `SCF_E`. Os eventos SCF históricos registram a energia base; o ledger, checkpoints, energia final e gradientes registram a energia total corrigida. A identidade do protocolo registra a dispersão, parâmetros, versão do backend opcional e hashes do código. O mesmo modelo é usado em todas as avaliações de uma busca. A ausência de D3 é erro explícito; não há substituição por D2. Ghosts com dispersão não são suportados.

A implementação reaproveita o D2 histórico (`dispersion_r5.py`) e restringe a opção a PBE com s6=0.75, pares apenas, elementos da tabela original. D2 não é D3 e não é uma nova parametrização ADTS. D3(0) e D3(BJ) são adaptadores experimentais para `dftd3.interface`, com parâmetros publicados de HF/PBE/PBE0 quando presentes e opção explícita de ATM. Não são implementação nativa D3; a dependência não estava instalada e o download falhou. Não se qualifica numericamente D3 nesta revisão. Proíbe-se parametrização D3/D2 automática para PBEh customizado. Não há D4 nem funcional de longo alcance integrado.

Input de prova:

```text
! PBE STO-3G ENGRAD
%method
 dispersion d2
end
%pal
 nprocs 2
end
%maxcore 400
* xyz 0 1
O 0 0 0
H 0.75672341159 0 0.58209493199
H -0.75672341159 0 0.58209493199
*
```

D3 experimental: `dispersion d3zero` ou `dispersion d3bj` em `%method`, `dispersion_atm true` opcional. É necessária instalação compatível de `dftd3` (não incluída). Não usar para produção antes dos testes de energia e gradiente com a biblioteca real. As opções sem dispersão preservam o contrato R23. Nenhuma alteração dos algoritmos R22.

## Qualificação interna (item 5.3)

Sete casos moleculares nativos HF/PBE/PBE0 STO-3G, duas threads, tolerância Cholesky 1e-10: H2O HF, OH doublet HF, OH- PBE0, H2O PBE, H2O PBE0, H2O PBE0 GC1/26 e Si(OH)4 HF (33 AOs). Todos repetíveis nas condições testadas, erro direcional E/g máximo 5.51e-7 Eh/bohr, critério provisório 3e-6. Cada teste usa uma direção de deslocamento e diferença central h=0.001 bohr; não é checagem de cada componente ou validação externa. H2O GC1/26 tem torque residual 0.00777 Eh; a precisão angular não foi qualificada. Geometrias construídas para teste, não otimizadas nem extraídas da Rota C. Si(OH)4 E=-583.2100457079109 Eh, primeira E/g 13.60 s, repetida 13.00 s. H2O HF primeira E/g 25.81 s (inclui JIT), repetida 0.0366 s. Os tempos não são ganhos medidos em relação à R22 nem estimativas de produção. O ambiente tem 4 CPUs de quota e 4 GiB de limite cgroup; duas threads por tarefa.

## Dispersão e selas (item 5.4)

D2 isolado no dímero de água: erro máximo de diferenças finitas cartesianas 7.98e-12 Eh/bohr, invariância a rotação, translação e permutação testada. PBE-D2/STO-3G: água e dímero passaram fechamento, adição de energia/gradiente e diferença finita direcional. Dímero E_base=-150.4371034416008 Eh, E_corr=-150.43803117985973 Eh, E_disp=-0.000927738258929472 Eh; erro direcional 1.12e-8 Eh/bohr. Valores incluem termos intramoleculares e não são energia de ligação. Tempo aquecido 3.77 s base e 3.65 s corrigido, não evidência de aceleração. Quatro protocolos inválidos rejeitados. CLI ENGRAD PBE-D2 água terminou normalmente.

NH3 HF/STO-3G OPTTS R24: índice 1, E=-55.43766531021239 Eh, ||g||=1.2026973e-6 Eh/bohr, frequência -1081.376828 cm-1, 39 avaliações, 3.08 s com JIT aquecido. A geometria final serviu de chute para PBE-D2/STO-3G OPTTS: índice 1, E=-55.69636083293765 Eh, ||g||=5.8311765e-7, frequência -866.910339 cm-1, 42 avaliações, 79.46 s incluindo JIT. RMSD após alinhamento próprio com ordem atômica fixa 0.0188162 Å, sobreposição absoluta dos modos imaginários ponderados por massas 0.999999999995. Duas Hessianas numéricas na classificação. Não foi executado IRC; não há comprovação integral de conectividade entre superfícies nem comparação de barreiras. Não subtrair energias absolutas de métodos diferentes.

## Protótipo R25 (item 5.5)

`research/stage5/range_eri_r25.py`: adaptação do núcleo R19 para o operador erf(omega*r12)/r12. Para rho=p*q/(p+q), lambda=omega/sqrt(omega^2+rho), rhoLR=rho*lambda^2; os auxiliares são lambda*(-2*rhoLR)^n F_n(rhoLR*|P-Q|^2). Derivadas de centros via recorrências de Hermite, quarta por translação. 55 amostras de quartetos contraídos, 3 valores de omega (0.15, 0.25, 0.8), H2O/STO-3G (7 AOs) e O-H/6-31+G(d,p)-6d (24 AOs). Erros máximos 1.11e-16 Eh contra soma histórica R5 e 2.97e-9 de derivada direcional; simetria, omega=0 e limite grande testados. Na matriz H2O, os menores autovalores das matrizes LR e full-LR foram positivos (3.63e-14 e 1.33e-6). O teste é interno, não comparação externa de ERIs. Não há Cholesky LR, Fock LR, adjunto LR ou XC correspondente integrados. Não anunciar LC ou wB97X-D3 como disponível.

## Reproduzir

Use uma cópia íntegra do motor integrado R22, extraia o overlay cumulativo R23/R24 na raiz dessa cópia. Verifique `sha256sum -c R24_OVERLAY_SHA256SUMS`. Python, NumPy 2.3.5, SciPy 1.17.0, Numba 0.65.1; não é atualização Standalone. Não reutilize checkpoints de outra revisão.

```sh
./adts-r24 --version
./adts-r24 examples/R24_DISP/water_d2.inp
ADTS_QUAL_RESULTS=/tmp/qualification.json NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python R12/qualify_r24.py
ADTS_DISP_RESULTS=/tmp/dispersion.json NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python R12/test_dispersion_r24.py
ADTS_SOURCE="$PWD" ADTS_RANGE_RESULTS=/tmp/range.json NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python research/stage5/test_range_eri_r25.py
```

Use `ADTS_CLI_DIR` novo para incluir os testes CLI no script de dispersão. O script de qualificação aceita `ADTS_CASES` como lista CSV de nomes para selecionar casos. Arquivos de evidência e JSONs trazem geometrias e parâmetros exatos.

## Próximos critérios obrigatórios

Qualificação independente em referências publicadas (PySCF/ORCA ou outras, não obrigação de reproduzir outro programa para um método próprio); rotação e grade, difusas e d, estabilidade eletrônica e continuidade em caminhos; completar/qualificar D3 real; Cholesky e Fock LR com derivadas; parametrização ADTS-AE só após dados reacionais independentes; testes de transferibilidade com conectividade; perfis completos de silicatos em condições relevantes, escala NPAD e tempo total. A etapa 5 não está concluída. BFE e APR permanecem reservados.

Referências: Grimme, JCC 27 (2006) 1787–1799, DOI 10.1002/jcc.20495; Grimme et al., JCP 132 (2010) 154104, DOI 10.1063/1.3382344; https://dftd3.readthedocs.io/en/latest/api/python.html. As referências históricas R19/R23 permanecem aplicáveis.

## Auditoria adicional de base difusa e rotação (nova bateria)

Três cálculos E/g adicionais terminaram: OH- PBE0/6-31+G(d,p)-6d (24 AOs, rank 225), H2O PBE0/GC1-200 e GC2-590, ambos STO-3G. Erros direcionais respectivamente 4.82e-7, 6.69e-8 e 7.06e-8 Eh/bohr. Entretanto, erros máximos após rotação própria, com a grade de produto 30/12/24 fixa: 9.51e-5, 1.37e-4 e 1.16e-4 Eh/bohr. Todos **reprovados** na meta angular provisória de 1e-5; GC2 reduz torque na orientação original a 2.82e-15 Eh mas não certifica a invariância rotacional do gradiente total. A grade XC é uma fonte possível de erro comum, a ser isolada com testes de grades Lebedev e cavidades. Não mudar grade no meio de uma trajetória; escolher protocolo fixo antes da busca. A primeira tentativa de registro desta bateria falhou por serialização de booleano NumPy; o script foi corrigido e toda a bateria foi executada novamente. Resultados: `benchmarks/R24_DISP/extended_results.json`.
