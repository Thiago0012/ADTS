# IM01-W · Qualificação integrada em água

**Decisão · aprovação restrita.** A inversão da amônia completou o fluxo nativo com SC01. A rota cis do peróxido completou o fluxo na variante experimental EVD. Não há demonstração de duas selas distintas entre os mesmos mínimos em água nem qualificação geral para silicatos ou aluminatos. A árvore de referência preserva as equações do motor da IM01. A mudança do lançador permite acionar o SC01. O arquivo IM01W_EVD.diff documenta uma alteração de álgebra linear testada em cópia separada.

## Comparação pareada

HF/STO-3G cartesiano, singlete. Solvente contínuo SC01, ε 78,4, 590 nós por átomo. Valores de barreiras eletrônicas em kcal/mol a partir dos mínimos, arredondados à precisão em que coincidem os dois sentidos. Frequências imaginárias em cm⁻¹. Δ representa água menos gás.

| Mecanismo e protocolo | Gás | Água | Δ barreira | Frequência no gás | Frequência na água |
|---|---:|---:|---:|---:|---:|
| NH₃, nativo | 11,14110 | 14,49140 | +3,35030 | 1081,377i | 1227,639i |
| H₂O₂ cis, EVD nas duas fases | 9,13955 | 5,48409 | −3,65546 | 685,016i | 589,792i |

A água estabiliza os mínimos da inversão de NH₃ mais que a sela, no balanço de energias otimizadas deste modelo. Na torção cis a estabilização relativa favorece a sela. As diferenças incluem mudança de geometria. Não são barreiras de energia livre ou predições quantitativas de cinética. O conjunto não cobre DFT, solvente explícito, funções difusas ou calibração termoquímica.

**NH₃.** E da sela aquosa −55,44343116656126 Eh, norma do gradiente 1,86953×10⁻⁷ Eh/bohr. Seis modos e quatro trajetórias com extremos confirmados. As duas malhas deram diferença máxima de caminho de 0,0006003 bohr√u. Houve 450 E/g em 614,45 s. As etapas OptTS, Freq e IRC acessaram 58, 31 e 423 geometrias via replay, sem novo SCF. A entrada com a semente duplicada produziu uma única conexão. Ao refazer o OptTS com 974 pontos, a energia da sela mudou 3,12×10⁻¹⁰ Eh e a maior variação nas frequências foi de 0,0003041 cm⁻¹. O IRC foi medido com 590 pontos. A repetição em gás usou os registros originais. Quatro testes negativos bloquearam trocas de cache entre gás e água, pacote de TS em gás para água e cache de outra quadratura.

**H₂O₂ cis.** A execução EVD aquosa usou 721 E/g em 1.282,53 s. E = −148,76750118888788 Eh e ||g||₂ = 1,95656×10⁻⁷ Eh/bohr. O diedro mudou entre aproximadamente −97,1° e +97,1°. Diferença máxima de caminho de 0,0004706 bohr√u. Controle em gás com o mesmo EVD, parâmetros, semente e orçamento de 1.550 E/g, consumindo 1.084 E/g. A barreira em gás difere da IM01 por menos de 9×10⁻⁹ kcal/mol. Os custos incluem concorrência variável, sem estimativa de aceleração.

## Falhas de SCF e controle numérico

O perfil TightSCF exige |ΔE| < 10⁻¹⁰ Eh e resíduo < 10⁻¹¹. Os IRC nativos do H₂O₂ cis e do SiH₂O pararam depois de 309 e 247 registros válidos. Os arquivos dos processos que abortaram indicam local=false por falha de execução. As Hessianas dos TS foram verificadas em separado. Repetir os pontos faltantes com inicialização fria e todos os registros válidos anteriores preservados reproduziu o erro aos 160 ciclos. Nenhum SCF reprovado foi usado para formar Hessianas.

A inspeção no ciclo final mediu ||Xᵀ S X − I||F, com X = S⁻¹ᐟ². Alterar somente a diagonalização de F com X fixo manteve o patamar do resíduo. Em seguida foi variado apenas o driver LAPACK da diagonalização de S. Os dois controles alternativos preservam o critério de convergência.

| Primeiro ponto recusado | Erro métrico EVR | Resíduo EVR frio | Erro métrico EVD | Resíduo EVD | Ciclos EVD |
|---|---:|---:|---:|---:|---:|
| H₂O₂ cis | 7,44×10⁻¹³ | 1,216×10⁻¹¹ | 7,78×10⁻¹⁵ | 3,97×10⁻¹² | 18 |
| SiH₂O | 3,23×10⁻¹³ | 1,498×10⁻¹¹ | 8,15×10⁻¹⁵ | 2,82×10⁻¹² | 22 |

O controle EV concordou com EVD dentro de 2×10⁻¹³ Eh. O menor autovalor de S superava 0,32 nos dois casos. A evidência localiza o problema no cálculo do ortogonalizador nessas geometrias. A execução subsequente usou EVD em todas as geometrias da variante com identidade própria. Antes de uma promoção, testar outras bases, matrizes quase degeneradas, gradientes por diferenças finitas e regressões de DFT. Não foi afrouxada nenhuma tolerância.

## Sistemas de silício e alumínio

- **SiH₂O planar.** O primeiro ensaio atingiu o limite de busca e o refinamento alternativo chegou a um ponto de índice dois, 3623,904i e 1242,341i cm⁻¹ em uma reclassificação independente. A auditoria de QC agora confere os dois intervalos negativos e a ausência de modo instável único. O classificador Q01 permaneceu inalterado.
- **SiH₂O não planar.** Partindo da estrutura de referência em gás, o OptTS encontrou um TS local de 2106,299i cm⁻¹ em 43 E/g no perfil nativo. O mesmo número de avaliações foi necessário com EVD. Na variante, o IRC solicitou 1.166 E/g, com 1.137 novos e 29 reusados. As quatro trajetórias chegaram a mínimos com seis modos positivos. O monitor encontrou curvatura transversal negativa e vetou a ligação entre as duas bacias. A verificação adicional usou 40 novos E/g para formar o complemento completo em dois pontos vizinhos, um por resolução, com estênceis de 0,003 e 0,003/√2 bohr√u. Em cada caso, exatamente um dos cinco autovalores transversais foi negativo. Nos arcos de 2,505402 e 2,500665 bohr√u, os menores valores no estêncil fino foram −0,00534428 e −0,00592634 Eh/(bohr² u). As duas diferenças de norma espectral entre estênceis ficaram abaixo de 1,66×10⁻⁶ Eh/(bohr² u). A presença de uma instabilidade local não demonstra bifurcação. O perfil IM01W_SiH2O_profile_REVIEW.csv é mantido exclusivamente para análise.
- **Si(OH)₄.** A geometria da sela gasosa deu ||g||₂ = 0,00890281 e 0,00890161 Eh/bohr com 590 e 974 nós. Na direção normalizada do modo instável do gás, a curvatura obtida dos gradientes mudou de sinal em água. Com passos 0,003 e 0,0015 bohr√u, os valores aquosos foram +2,4624×10⁻⁵ e +2,4341×10⁻⁵ Eh/(bohr² u). O erro absoluto entre a derivada de energia e a projeção do gradiente ficou abaixo de 1,5×10⁻¹⁰ Eh/(bohr√u). O valor positivo fora do ponto estacionário não classifica um mínimo. O piloto de 974 pontos com solver CG automático foi interrompido após 219 s até o primeiro ciclo. Com limite de memória de 5.000 MiB foi possível usar o solver denso automático para a avaliação vertical. A reotimização em 590 pontos consumiu 260 E/g em 8.117 s. Três mudanças de carta ocorreram no limite de deslocamento de 0,6 bohr√u. A busca terminou sem classificação. Nenhum IRC foi iniciado para essa geometria. Recomenda-se investigar outras sementes e continuação de solvente sob protocolos explicitamente separados.
- **Si–O–Si.** Três avaliações em 350 nós por átomo para a hipótese de ponte de 18 átomos. Erro absoluto na primeira derivada de 1,10×10⁻⁹ Eh/(bohr√u), curvaturas por energia e gradiente de −0,01027315 e −0,01027286 Eh/(bohr² u). ||g||₂ = 0,21177 Eh/bohr. É uma triagem direcional, sem TS. O uso de quadratura menor limita comparações.
- **Domínio do SC01.** HCN, AlOH e as duas composições Si–O–Al foram recusados por ausência de uma classe compatível de elementos equivalentes. Na geometria trans do H₂O₂, o contraste entre centroides perde posto. A rede com cis e trans foi recusada nas duas ordens de sementes. Esses casos pedem um referencial diferenciável com domínio mais amplo. Nenhum caso foi transferido silenciosamente para gás.

## Rastreabilidade

Sessão Relay a9db6163-f5b2-4ec2-b635-e2620e8bdd13. IM01W_water.zip reúne 13.011 arquivos brutos e inputs com SHA-256 por caminho em IM01W_SHA256SUMS.txt. O ensaio de gás da amônia foi reproduzido em 450 pontos sem avaliações novas. Oito testes de regressão de leitura de input, SCF e monitor transversal passaram. O guia IM01_WATER.md descreve o uso. IM01W_GATES.json reúne critérios e resultados, IM01W_SCF.json detalha a ablação e IM01W_CIS_PAIR.json compara as duas fases. As séries de energia indicam o sentido e a resolução. A pasta raw inclui registros originais, recusas, trajetórias e checkpoints. Os cálculos EVD têm nomes com evd. Use os arquivos de resultados junto com os critérios, pois a concordância empírica do caminho isoladamente não substitui o monitor transversal. O pacote de código mantém as ferramentas de verificação em qc/im01w.
