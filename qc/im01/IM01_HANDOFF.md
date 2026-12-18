# ADTS R31.4 · Qualificação integrada IM01

**Decisão técnica · PASS_SELECTED.** O fluxo local de OptTS, Hessiana e frequências e a verificação de conectividade podem ser usados no perfil experimental descrito. A promoção a padrão geral para química de silicatos e aluminatos permanece bloqueada. A principal evidência positiva é a recuperação de duas selas entre o mesmo par de mínimos a partir de duas sementes do H₂O₂. A principal limitação é o acompanhamento de trajetórias muito moles e a distinção entre curvatura negativa local e mecanismo demonstrado.

## Evidência nuclear

HF/STO-3G cartesiano, moléculas isoladas no gás, singletes. Barreiras eletrônicas em kcal/mol dos mínimos dos sentidos − e + até a sela. A orientação do modo é arbitrária. Chamadas E/g contam chaves distintas, com orçamentos globais e reuso exato. Uma linha representa um caminho, sem duplicar as resoluções.

| Caso | Frequência imaginária, cm⁻¹ | Barreiras − / + | E/g | Evidência |
|---|---:|---:|---:|---|
| NH₃ | 1081,377i | 11,141 / 11,141 | 450 | Inversão piramidal. Integrado e separado. |
| HCN/HNC | 1248,638i | 69,251 / 49,941 | 795 | Migração C–H/N–H. Quatro modos nos dois mínimos lineares. |
| AlOH/HAlO | 1631,398i | 104,302 / 59,386 | 895 | Migração O–H/Al–H. Um mínimo angular e um linear. |
| H₂O₂ trans | 48,124i | 0,0713 / 0,0713 | 1232 | Torção mole. Recuperação após limite de iterações. |
| H₂O₂ cis | 685,016i | 9,140 / 9,140 | 1063 | Outra rota entre os mesmos mínimos quirais com rótulos fixos. |

O custo de AlOH é do ensaio molecular de desenvolvimento, com confirmação de todas as direções transversais disponíveis nos monitores e auditoria dos checkpoints. A validação final pela interface foi realizada para NH₃, HCN/HNC e H₂O₂. As diferenças de um programa externo, o erro da base, a solvatação, a exatidão termoquímica e o desempenho em moléculas grandes não foram medidos aqui. A barreira de 0,0713 é particularmente sensível à descrição eletrônica e não é uma previsão experimental.

### O que mudou a decisão

- **Duas selas.** O OPTTS inicial atingiu o limite de iterações para trans no ensaio de SCF estrito. A correção da posição por coordenadas internas, a separação de escalas e o controle da precisão foram necessários nos ensaios positivos. A primeira rede foi reconstruída de dois conjuntos de registros nativos, 2178 E/g. A repetição com histórico próprio, retomada duas vezes, consumiu 2175 E/g antes do controle transversal ampliado. ΔE máximo das selas 1,43×10⁻¹³ Eh e diferença máxima de frequência 2,38×10⁻⁷ cm⁻¹. A auditoria final adicionou 120 E/g, total 2295. A rede e as trajetórias foram reproduzidas integralmente sem novo SCF. Essa repetição prova a rastreabilidade e a estabilidade nos históricos observados. Não estima a cobertura de uma busca global.
- **Execução em etapas.** O teste periódico de NH₃ foi executado com reconstrução real da Hessiana a cada duas tentativas. Antes do monitor ampliado, o cálculo integrado consumiu 426 E/g. As etapas independentes consumiram 58, 31 e 397. A energia da sela coincidiu e a diferença máxima de frequência foi 4,86×10⁻⁹ cm⁻¹. O perfil final adicionou 24 avaliações ao conjunto integrado. A execução posterior de IRC com os registros do conjunto final usou 423 chaves e zero SCF novos. No teste de não regressão sem TightSCF, a mudança de código do controle de precisão manteve o espectro e a energia de NH₃.
- **Controle linear.** A triagem por posto detectou mínimos quase lineares tratados como angulares e uma rejeição de geometria em AlOH. A confirmação separada recuperou os graus ausentes. As flexões do HAlO linear ficaram em aproximadamente 456,67 cm⁻¹. Os pontos originais das trajetórias foram mantidos.
- **SiH₂O em revisão.** TS local a 2035,969i cm⁻¹. Os dois esquemas chegaram aos mínimos com transferência de H3. As distâncias Si1–H3 e O2–H3 passaram de 2,205 e 0,985 Å para 1,423 e 2,595 Å. Uma inspeção limitada a duas direções havia aprovado o fluxo legado. Em 20 pontos verificados nas duas malhas e nos dois integradores, 12 tiveram curvatura transversal negativa. Perto de 2,32 bohr√u, o menor autovalor é aproximadamente −0,01342 Eh/(bohr² u). O desacordo entre as matrizes é da ordem de 10⁻⁶ nas mesmas unidades. A versão consolidada devolve `transverse_review` nos dois casos. **A aprovação anterior fica revogada.** Os dados não bastam para afirmar bifurcação ou atribuir uma nova sela.
- **Si(OH)₄.** O último centro aceito no caso histórico HF_TS2 tinha duas direções negativas fora da estacionariedade. A continuação transversal encontrou uma mudança de sinal da derivada entre −0,455 e −0,470 bohr√u e um ponto de índice um. O primeiro teste de posição falhou com 5,8114×10⁻⁴ bohr√u. Após correção e nova Hessiana, o valor caiu para 1,6090×10⁻⁶. E = −583,3727191367718 Eh, ||g||₂ = 7,34636×10⁻⁸ Eh/bohr, 21 modos, 183,136i e menor frequência real de 52,509 cm⁻¹. Os H3 e H9 respondem por 68,7% da participação de massa no modo instável. A busca dirigida usou o modelo arquivado da Q02.1 e o ensaio específico `profile_si.py`. A descoberta dessa sela a partir de uma geometria arbitrária com um único OptTS não foi demonstrada.
- **Pontes.** Três geometrias propostas, sete E/g cada. O par neutro Si–O–Al tem 16 átomos. O aniônico e o caso Si–O–Si têm 18 cada. Os módulos de gradiente foram 0,23852 para Si–O–Al neutro, 0,25128 para Si–O–Al aniônico e 0,21700 Eh/bohr para Si–O–Si. As curvaturas direcionais foram −0,005077, −0,004524 e −0,009818 Eh/(bohr² u), respectivamente. O erro absoluto da primeira derivada na malha fina foi inferior a 3×10⁻⁹ Eh/(bohr√u). São testes de consistência de derivadas em uma direção de formação/ruptura e transferência de próton. Nenhum dos três pontos é estacionário. A base mínima sem funções difusas é especialmente limitada para o ânion.
- **SN2.** A Q02.1 já tinha identificado a troca dos dois cloros no modo do TS local. O piloto prévio de IRC não comprovou mínimos. Permanece como controle histórico em `qc/q021/Q021_OPTTS_HANDOFF.md` e não entra nos resultados aprovados da IM01.

## Limites de uso e próximos critérios

A validação em fases separa componentes que podem falhar de forma independente. Primeiro exigir estacionariedade e índice. Depois verificar estabilidade da posição, trajetórias e bacias. Confirmar por inspeção química da numeração e dos modos. As buscas são locais, condicionadas a sementes. Antes de recomendar o perfil como padrão geral, exigir ensaios cegos com novas geometrias, dispersão de sementes, moléculas maiores, tratamento adequado de ânions e água, comparação entre bases e descrições eletrônicas e pelo menos uma condensação Si–O–Si e outra Si–O–Al com todos os extremos verificados. A redução da energia ou do resíduo em uma tentativa isolada não satisfaz esse conjunto.

## Rastreabilidade

O guia de entrada está em `IM01.md` na raiz. As equações e limites ficam em `qc/im01/IM01_METHOD.md`. A tabela de decisão é `IM01_GATES.json` junto com `IM01_VALIDATED.csv`. Os dados com sufixo INITIAL_AUDIT, os campos de êxito dos pilotos e os logs antigos são históricos. No inventário JOBS, o indicador de conexão refere-se apenas à auditoria de referência por trabalho. Os novos controles finais pela interface estão em `audit/extended`. A amostra curta e os controles reusados impedem estimar uma taxa populacional de sucesso.

Os arquivos de evidência foram divididos por grupo. O manifesto de arquivos brutos usa SHA-256 por caminho relativo. Os arquivos de controle e de auditoria incluem testes negativos, as duas interrupções da Cloud, saídas intermediárias e os prefixos confirmados. O volume transfer contém os cálculos de transferência de H e a revisão dos autovalores transversais. Bridge contém os testes de Si e Al. Torsion contém também os ensaios censurados por custo. Os tempos não são aditivos, pois houve concorrência em duas CPUs. As duas execuções trans anteriores foram interrompidas por orçamento após cerca de 715 consultas lógicas cada e progresso inferior a 0,04 bohr√u. Nenhuma foi contada como conexão.

O código experimental inclui o argumento nativo de precisão do SCF. A identidade do motor é calculada sobre seus fontes. Os protocolos de desenvolvimento anteriores a essa alteração correspondem à árvore engine da base 4717495. Os controles de qualificação finais usam o motor já atualizado. Preserve os dois conjuntos ao reproduzir. Não reutilize binários ou instale ambientes virtuais dentro de engine.

## Encerramento dos pilotos e regressão

No Si(OH)₄ foram feitas quatro tentativas por variante, em ordem − grossa, − fina, + grossa e + fina, cada uma com cota de 14 consultas ao oráculo durante a propagação. Os passos aceitos depois do lançamento foram 0/0/0/0 na variante inicial e 1/0/1/0 na adaptativa. Todas esgotaram a cota. O comprimento de arco inclui o deslocamento inicial. O decréscimo de energia no lançamento por si só não demonstra conectividade.

O ensaio de escala de diferenças finitas compara o vetor de curvatura a(h) com a(h/√2), no mesmo referencial da Hessiana. Exige ||Δa|| ≤ max(0,01 ||a(h/√2)||, 10⁻⁵) e meio passo inicial vezes a norma da curvatura ≤ 0,25. Para h de 0,003, 0,006 e 0,012 bohr√u, os desacordos relativos foram 12,81%, 3,48% e 0,555%. Só o último par passou. Essa melhora local permanece experimental em `scaled.py` e `launch.py`. A concordância de dois estênceis não estabelece o erro de truncamento. **O IRC do Si(OH)₄ permanece inconclusivo.**

A regressão consolidada aprovou 39 testes unitários, 19 grupos de integração e seis trajetórias em potencial analítico comparadas com Radau. O erro máximo de distância de polilinha no conjunto analítico foi 8,161×10⁻⁴. O teste de leitura inicialmente supunha quatro átomos para todas as entradas. A inclusão do HCN expôs essa hipótese incorreta. O teste agora exige três átomos para HCN e quatro para as demais entradas atuais. O log inicial foi preservado. A repetição da rede com o lançador consolidado confirmou os dados científicos de ambas as sementes, incluindo certificados e trajetórias, sem novas avaliações eletrônicas. Tempos, memória e contadores de reutilização ficam fora da igualdade.

### Reproduzir a auditoria da rede

Extraia o volume IM01_audit.zip em uma pasta externa definida na variável LAB, preservando a árvore audit. A partir da raiz do código com ambiente Python ativo, use um diretório de saída novo.

```bash
./adts-im01 qc/im01/inputs/precision.inp --resume-from "$LAB/audit/extended/network" --replay-only --out repeticao
python qc/im01/verify_replay.py "$LAB/audit/extended/network" repeticao
```

O manifesto IM01_MANIFEST.json registra os volumes e arquivos versionados da campanha. Para verificar os 66.897 registros brutos, extraia os cinco volumes num diretório comum e execute `sha256sum -c IM01_SHA256SUMS.txt` ali. O volume de controles inclui o teste de integração de referência. O guia, os exemplos e as tabelas da IM01 estão no pacote de código. A tabela CLI registra ensaios de desenvolvimento. Para a decisão final, use GATES e VALIDATED.
