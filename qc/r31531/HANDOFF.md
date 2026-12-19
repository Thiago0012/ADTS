# ADTS R31.5.3.1 — OPTTS Mathematical Refinement

**Parecer experimental.** Preservar `refined` como opção explícita do OPTTS Advanced. O ganho mais consistente foi recuperar selas locais em vales curvos e reduzir o número de avaliações nos pares moleculares próximos de selas conhecidas. Permanecem em aberto a recuperação completa dos sistemas de transferência em água, o ganho de memória residente e a conectividade química. Sem promoção a padrão. A R31.5.4 não foi iniciada.

## Equações, execução e origem

- [MATH.md](MATH.md) deriva a atualização simétrica regularizada, erro de secante e do modelo, trabalho refletido, correção normal, condições de convergência local e transporte. O limite de erro depende da mesma raiz eletrônica, de regularidade da Hessiana e de limites de ruído. A escala estimada a partir do SCF não demonstra esses limites. A convergência demonstrada é condicional à aproximação de uma raiz não degenerada e aceitação local do passo completo.
- [PLAN.md](PLAN.md), [PROTOCOL.md](PROTOCOL.md) e [FROZEN.sha256](FROZEN.sha256) registram reserva, comandos, orçamentos, critérios e o congelamento do núcleo matemático. O motor e o contrato Q01 foram preservados. A referência histórica está em [Q02.1](../q021/Q021_METHOD.md), [Advanced](../r3153/protocol/MASTER.md) e [acervo](../r3153/protocol/ACERVO.md). O [código](../../research/r31531) utiliza a mesma interface de energia e gradiente para todos os elementos.
- [GATES.json](results/GATES.json) resume a auditoria. E/g representa uma avaliação conjunta de energia e gradiente. Os braços Q02, AB, 3153 e full correspondem a Q02, Q02.1, R31.5.3 e MR. Os testes distinguem estacionariedade, índice vibracional, identidade geométrica e mecanismo conectado. Foram qualificados apenas os três primeiros nos pares selecionados.

## Testes matemáticos reservados

| Método | Alvos recuperados em 42 casos | E/g totais | E/g por êxito | E/g em êxitos comuns, método / MR |
|---|---:|---:|---:|---:|
| Q02 | 16 | 4331 | 270,69 | 1315 / 998 |
| Q02.1 | 17 | 3444 | 202,59 | 1509 / 1394 |
| R31.5.3 | 17 | 3415 | 200,88 | 1325 / 1112 |
| MR | 23 | 3448 | 149,91 | 2104 / 2104 |

Nenhum falso positivo observado. Os 42 incluem 12 controles negativos ou de curvatura não resolvida. O MR recuperou 23 dos 30 alvos restantes. Contra R31.5.3 houve seis ganhos e nenhuma perda. Os seis ganhos pertencem à mesma família de ravinas, em três dimensões e duas intensidades de acoplamento. O custo agregado **aumentou** em 33 E/g, apesar da queda de 25,4% no custo por êxito e de 16,1% nos 17 êxitos comuns. A série suplementar de 14 casos deu 10, 6, 9 e 10 êxitos respectivamente. O MR empatou com Q02 e recusou as quatro classificações ambíguas. As famílias correlacionadas limitam qualquer inferência estatística.

### Diagnóstico causal e ablações

1. O modelo tangente prevê progresso ao longo do vale, mas a curvatura da trajetória gera um erro normal amplificado pela rigidez. Encolher o passo repetidamente não corrige esse termo. O corretor normal reduziu o residual do preditor em 157 de 161 aplicações. Esse indicador não garante a aceitação do passo nem a sela. Retirá-lo derrubou o resultado de 23 para 17, reduzindo o custo para 2782 E/g. A curvatura mais extrema (0,51) continuou sem solução nas dimensões 6, 21 e 45, com 12, 13 e 10 rejeições.
2. Substituir a memória multissecante por Bofill deu 20 êxitos (3141 E/g), suprimir sondas seletivas deu 20 (3097) e conservar apenas passos aceitos deu 20 (3121). A última variante ganhou um caso e perdeu quatro em relação ao MR. Os dados recusados contêm informação de curvatura e também podem prejudicar o passo seguinte. As ablações interagem e não permitem somar efeitos. O estêncil inicial central deu 21 êxitos e 3692 E/g.
3. As 33 sondas seletivas da reserva verificam a direção crítica em duas escalas. As três partidas de índice dois recuperaram índice um. As três famílias de curvatura ambígua foram recusadas em todas as dimensões. A diminuição de energia ou do residual isoladamente não estabelece o índice. Os três quartic acoplados excederam iterações, embora os dois mínimos exatos suplementares tenham sido recuperados. O vale de dimensão 45 esgotou 300 E/g. Ver [casos](results/reserved.csv), [diagnósticos](results/diagnostics.csv) e [ablações](results/analytical_summary.csv).
4. Em 18 modelos manufaturados com gradientes nativos, o maior erro de transporte interno corrigido foi 5,94×10⁻¹¹ comparado ao menor erro ingênuo de 5,83×10⁻⁴. A mudança de carta polar também foi testada em quadrática móvel. Isso não mede o erro completo de Hessianas moleculares. A memória de pares é limitada e a atualização tem posto ≤2r. O caminho principal ainda usa matrizes densas e diagonalização. A representação reduzida foi testada separadamente.

## Pares moleculares nativos, HF/STO-3G e EVD

| Alvo e meio | Q02 | Q02.1 | R31.5.3 | MR | Modo MR em cm⁻¹ |
|---|---:|---:|---:|---:|---:|
| H₂O₂ cis, SC02 590 | 45 | 45 | 44 | 38 | 589,6384 i |
| H₂O₂ trans, SC02 590 | 100 sem certificado | 48 | 84 | 41 | 147,6228 i |
| NH₃, gás | 47 | 47 | 46 | 40 | 1081,3722 i |
| HCN, gás | 26 | 26 | 26 | 23 | 1248,6367 i |
| **Total de E/g** | **218** | **166** | **200** | **142** | |
| **Identidade confirmada** | **3/4** | **4/4** | **4/4** | **4/4** | |

Os 15 certificados locais Q01 deram um modo negativo resolvido, sem modo incerto. Contra os centros arquivados, máximo de |ΔE| de 1,20×10⁻¹¹ Eh, dMW até 2,61×10⁻⁵ bohr√u, diferença espectral máxima de 0,0162 cm⁻¹ e sobreposição mínima do modo acima de 0,9999999999. Maior norma cartesiana de gradiente de 4,10×10⁻⁶ Eh/bohr. O trans Q02 foi censurado pelo orçamento, sem conclusão sobre seu limite assintótico. A comparação de custo nos três êxitos em comum com Q02 foi 101 contra 118 E/g. Ver [valores individuais](results/molecular.csv) e [pares](results/molecular_summary.csv).

Em água, MR consumiu 79 E/g contra 128 do Advanced (−38,3%) e 93 de Q02.1 (−15,1%). Contra o Advanced o tempo total de CPU caiu de 461,73 para 300,83 s (−34,8%), a soma dos tempos de parede caiu de 550,29 para 411,24 s e o maior RSS **subiu** de 661860 para 662304 KiB (+0,067%). Não há evidência de economia de memória do processo. No gás houve ganho de 12,5% em E/g e só 2,5% em CPU. A retomada parcial de cis AB exclui seu tempo da comparação. O custo total completo da campanha foi de 726 E/g pareadas mais 19 direcionais. As três tentativas interrompidas são adicionais. Os 26 registros importados já estão incluídos uma vez. Os 16 testes de regressão passaram e as 16 reproduções por checkpoint retornaram as mesmas decisões com zero E/g novas.

**Origem do ganho em água.** Em cis, 7 avaliações até o primeiro modelo contra 13 explicam a diferença de 6. Em trans, o Advanced anterior repetiu uma rejeição com ρ≈−0,12046 na mesma contagem de 16 E/g, mediu duas direções, declarou residual não representado na avaliação 24 e recorreu ao Q02 com mais 60. O MR construiu o primeiro modelo em 7, fez cinco passos aceitos e uma correção normal, chegou a 13 e encerrou em 41 após o estêncil de certificação. O fluxo anterior somou 84. Assim, 43 das 49 avaliações economizadas em água vêm de um único caso com reinício. Não é possível atribuir isoladamente essa diferença à memória. Dois alvos da mesma molécula e um único deslocamento por alvo não demonstram uma taxa geral de recuperação.

## Transferência aquosa, SC02 a 350 pontos

| Sistema | Posto / dimensão | E/g novas | Redução de ‖g projetado‖ | Razão de redução observada / prevista |
|---|---:|---:|---:|---:|
| Si(OH)₄ | 6 / 21 | 13 | 79,27% | 0,9950 |
| Si–O–Si | 1 / 48 | 3 | 16,00% | 0,9821 |
| Si–O–Al | 1 / 42 | 3 | 17,34% | 0,9825 |

A razão usa a função ½‖g‖². Para cada sistema, um único passo de 0,08 bohr√u foi avaliado fora do ajuste. Os oito pares centrais com h=0,003 apresentaram discrepâncias máximas de 8,35×10⁻⁷ Eh/(bohr√u) entre derivada de energia e gradiente direcional e de 2,65×10⁻⁶ Eh/(bohr² u) entre segunda diferença de energia e projeção da derivada de gradiente. São verificações internas em uma escala. O limite de memória impediu a grade de 590 nos três casos. O rótulo SiOH4_590 indica a geometria de origem. O ensaio histórico de dez avaliações em SC01 continua inconclusivo.

Não houve pares completos dos quatro otimizadores nos silicatos. Um passo restrito a uma ou seis direções não qualifica a recuperação, o índice nem uma ponte química. A prioridade científica permanece em água com SC02, incluindo validação de malha, e o gás serve de controle. Os custos desses pilotos estão separados do desempenho de localização. Ver [derivadas](results/directional.csv) e [passos](results/trials.csv).

## Arquivo e rastreabilidade

O arquivo raw.tar.xz contém os dados por braço, tentativas interrompidas, checkpoints, resultados negativos, versões descartadas, sondas e logs. A sessão GeoCore Relay `4252d7e0-0154-4a32-a5cd-0ae2ff1d89a6` reúne os dados, scripts, commit, diff, bundle incremental sobre e5337268 e SHA-256 dos membros. Reproduzir a conferência com [PROTOCOL.md](PROTOCOL.md) e salvar a saída de checkpoints.py em results/replay.log antes de rodar final_gates.py. Preservar os protocolos eletrônicos ao reutilizar pontos. A transmissão não contém chaves de acesso.

O conferente preliminar gates.py enviado ao Relay pressupunha êxito em todos os braços e abortou diante da censura Q02. Foi substituído por final_gates.py, que registra essa falha, computa extremos somente nos certificados e mantém o custo do caso censurado. Nenhum critério científico ou resultado bruto foi alterado.
