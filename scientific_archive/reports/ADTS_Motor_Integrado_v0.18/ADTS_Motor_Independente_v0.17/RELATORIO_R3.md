# ADTS v0.15 — R3: motor eletrônico independente

Data de referência: 10/12/2026. Protótipo de pesquisa, não uma versão de produção. Objetivo: independência de ORCA/Gaussian/xTB preservando B01–B07 e os resultados históricos. O arquivo v0.14 permanece byte a byte dentro do pacote cumulativo. Esta etapa implementa métodos conhecidos, não reivindica novidade da teoria eletrônica. A integração adaptativa é o foco científico do ADTS.

## Implementação

- EL01–02: dez elementos H, He, C, N, O, F, Na, Al, Si, Cl; bases STO-3G, 6-31G, 6-31G(d,p)-6d e 6-31+G(d,p)-6d (He somente STO-3G). Integrais gaussianas cartesianas s/p/d de um e dois elétrons, funções de Boys, repulsão nuclear, screening Schwarz. Dados de base publicados; verificar convenções antes de comparação cruzada.
- EL03/09: RHF/UHF, ortogonalização simétrica, DIIS, resíduos SCF, número de elétrons e spin. Não realiza análise de estabilidade SCF, controle de estados excitados ou tratamento multirreferência geral.
- EL04: MP2 restrito de todos os elétrons; denominadores pequenos rejeitados. FCI histórico H preservado, não generalizado a 100 elétrons.
- EL05: LDA (Dirac/PZ81) e PBE (GGA/PW92), ambos restritos. Malha multicêntrica com partição Becke sem correção de raios heteronucleares; derivadas analíticas do funcional em relação à densidade. Não é ωB97X-D3, nem inclui dispersão D3 ou troca de longo alcance. Não há semiempírico próprio parametrizado.
- EL06: gradientes nucleares analíticos HF s/p, densos, incluindo Pulay e repulsão nuclear. Outros níveis usam diferenças finitas. A aceleração para silicatos ainda não foi medida; gradiente atual é implementação de referência.
- EL07: Hessiana por diferenças finitas; classificação vibracional com projeção de rotações/translações. Não há Hessiana analítica geral.
- EL08: campo de reação eletrostático piloto autoconsistente, superfície de gaussianas expostas. Não é SMD, não inclui termos não eletrostáticos, gradientes bloqueados. A cavidade é discretizada e descontínua sob movimento nuclear; não usar para TS em solução.
- EL10: Cholesky de integrais em pares AO com tolerância, orçamento e rejeição por falha de posto. O custo não é ainda comparável aos pacotes maduros. GP R1 preservado; teste de integração em NH3 na carta de simetria. CLI `adts_el.py` recebe XYZ, calcula energia, gradiente, Hessiana ou refina semente. Não constitui busca global universal. O pipeline B04/B06 geral ainda não está integrado de ponta a ponta ao novo motor.

## Evidências reproduzíveis

`smoke.json`: HF STO-3G H2, H2O, OH, NaH, AlH3, SiH4, MP2 água com STO/6-31G, LDA água. `extra.json`: PBE água, malha refinada, rotação; OH- com base difusa/polarizada; CH4, HF, HCl, He; SiH4 polarizado. A cobertura de bases não implica precisão física validada para todos os elementos.

`analytic_grad.json`: quatro comparações de gradiente HF analítico/FD, discrepância máxima 1.07e-7 Eh/bohr. `choltest.json`: água, três comparações denso/Cholesky, diferenças até 4.45e-10 Eh. `regression.json`: FCI H2 com novas integrais -1.137275943782715 Eh (erro 2.85e-13 frente ao valor arquivado), seis controles negativos. `cli_water.json`: CLI gradiente aprovado. `cli_nh3.json`: refinamento full vibrational a partir de geometria ligeiramente assimétrica; norma gradiente cartesiano 1.073e-6 Eh/bohr, índice 1, frequência imaginária -1081.39 cm^-1, 126 avaliações SCF incluindo 124 solicitações de gradiente. Não é IRC.

### NH3: benchmark independente

`validation.json`, `polar.json`, `adaptive_nh3.json`: carta com raio triangular H e altura N. Início por mínimos espelhados e perturbações, sem geometria final TS como entrada do refinador. HF/STO-3G 11.1411 kcal/mol (Hessiana completa índice 1), HF/6-31G 0.3732, MP2/6-31G 0.8085, LDA/STO-3G 9.3428, HF/6-31G(d,p)-6d 5.5110, MP2/6-31G(d,p)-6d 6.2050. As duas últimas são selas na carta reduzida, sem nova Hessiana completa. PBE polarizado interrompido por orçamento de execução; não há resultado válido. Literatura ~5.8–5.9 kcal/mol, comparação indicativa, não equiparar energia eletrônica a entalpia/tunelamento. O GP R1 com oito observações e seis aquisições propôs q=[1.8998239128, -1.39e-10], refinou para [1.9000825171, 2.91e-11], gradiente reduzido 1.91e-7. Os dois relaxamentos na carta recuperaram mínimos espelhados; não IRC. 70 avaliações energéticas até GP final, 273 incluindo refinamento e relaxamentos. Sem baseline de custo igual, sem alegação de aceleração.

### Rota C: primeiro cálculo próprio multieletrônico

Três XYZ do acervo privado fornecido pelo usuário, hashes preservados em `real.json`, cópias em `inputs/`. Carga -1, singlete, 17 átomos, 100 elétrons, 65 AOs STO-3G, fase gasosa. Todas as seis energias foram calculadas novamente, não importadas dos outputs ORCA. HF denso e PBE/Cholesky, malha (35,12,24) não convergida sistematicamente para silicatos. Valores relativos aos respectivos RCs em kcal/mol:

| Geometria ORCA | HF/STO-3G | PBE/STO-3G |
|---|---:|---:|
| RC | 0 | 0 |
| TS1 | -0.257178 | 8.598464 |
| INT | -32.567614 | -9.143815 |

A barreira eletrônica ORCA (v0.14) é 6.377446 kcal/mol no protocolo ωB97X-D3/6-31+G(d,p)/SMD água. PBE difere em +2.221018 kcal/mol na diferença de energias em geometrias fixas. HF inverte a ordem RC/TS. Não são barreiras próprias: geometrias não foram reotimizadas e gradientes/Hessianas não calculados nessa PES. Erro inclui nível teórico, base, solvente e discretização; não é erro isolado de algoritmo ADTS. Não houve descoberta de TS silicato nesta etapa.

### Solvente

`solvent_test.json`: matriz Coulomb de cargas gaussianas na superfície de cavidade molecular, q=-(1-1/eps)A^{-1}v, Epol=v^T q/2; derivada variacional da energia em relação à densidade adicionada ao Fock. Teste Born para carga pontual central em esfera R=3 bohr eps=78.4: -0.1645408163 Eh exato; malhas 50/100/200/400: -0.1916118651, -0.1828211404, -0.1770601757, -0.1732005304 Eh, erro final 5.26%. H2O e OH- eps=1 reproduzem vácuo; eps=78.4 converge eletronicamente, mas mudança de 100 para 200 pontos por esfera altera a energia total relativa em cerca de 0.86 e 2.10 kcal/mol respectivamente. Não aprovado para produção. `cli_solvent_guard.json`: bloqueio de gradientes em solução confirmado. Próximo desenvolvimento exige superfície suave, convergência de cavidade e validação solvatada; parâmetros eletrostáticos piloto não calibrados, não SMD.

## Preservação e escopo

Manifesto v0.14: 457 entradas, todas SHA-256 corretas; 458 arquivos incluindo manifesto. Novo manifesto global inclui entradas antigas e novos arquivos. R2 FCI preservado, B03 original reutilizado, GP R1 extraído sem alteração da classe. Foram reexecutados testes direcionados, não os 94+ testes históricos integralmente. Pequenos controles de memória e validação de entrada acrescentados no fechamento. Não houve alteração de GitHub. O pacote contém geometrias privadas; manter privado. Limites explícitos não são restrições conceituais à expansão futura, mas proteção contra resultados não validados.

## Decisão científica

Motor eletrônico próprio funcional em fase gasosa e domínio piloto. Confiabilidade química para a pesquisa Si/O/Al exige funções difusas e polarização, DFT com tratamento de troca/correlação e dispersão adequados, solvatação suave e derivadas eficientes. Para validar descoberta prospectiva: usar apenas extremos, reservar TS/IRC, exigir convergência completa, índice 1 e conectividade, comparar com referências e contabilizar custo. Não declarar v1.0 nem uso de produção nesta etapa.
