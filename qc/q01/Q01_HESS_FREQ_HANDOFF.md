# Q01 → revisão para OPTTS/IRC

**Decisão condicional.** A referência nuclear empírica está utilizável no escopo HF/STO-3G testado e nos controles PBE/STO-3G aquosos. Bloquear a promoção geral de PBE em gás por falha de invariância rotacional. Não iniciar Q02 sem revisão. Nenhuma conectividade molecular foi calculada.

| Marco | SHA ou identificação |
|---|---|
| SC01 | `3cccfe2970ce6b6a7adb42b4d2852bc1edd7cdfa` |
| Instalação P01 | `26f16b46aae8a8f8ce71de9cb3679edddbe52e41` |
| Implementação científica final e resultados Q01 | `2370512c3ca4a88dd11a1e366bec5a97923a361b` |
| Branch | `Thiago0012/ADTS · research/r314-q01-hess-freq` |
| GeoCore Relay | `7cc2999b-2895-4464-8f74-921380ab6240` |

O commit seguinte ao científico acrescenta apenas documentação e manifesto. O SHA da ponta publicada está no recibo Q01_COMMIT.txt. Código e evidência podem ser recuperados pelo SHA científico sem buscar a main.

## Contrato mínimo

Usar engine/R12/run_r314.py, primeiro --version e --plan, depois um input nativo FREQ em diretório novo. Reutilizar os inputs Q01/*/run.inp do pacote Q01_native.zip. DW é OPT com certificação final automática. Não há keyword HESS isolada. Dois threads, bloco 256, HF ou PBE, STO-3G, chol_tol 1e−10, GridLebedev, SC01 Water-GC2 quando aplicável, gtol 1e−5 Eh/bohr, ctol 1e−6 Eh/(bohr² u), hess_step 0,003 bohr √u. Os limites rígidos e a malha são parte do protocolo.

* `integrated_r314.Session(native,masses,Policy(),budget)` aceita native.pid fixo e native.eg(R) → E,g com matriz N×3 em bohr e Eh/bohr. Criar nova sessão se mudar protocolo, massas, unidades, ordem, frame, versão ou raiz. Nunca importar certificados por proximidade. `session.certify(x)` reutiliza o mesmo ponto exato, verifica o domínio e devolve cópia. Uma repetição em RAM não acrescentou E/g. Em disco usar --resume com mesmo input e fingerprint. O teste em H₂ leu sete registros com zero avaliações novas.
* `hess_r314.complete_stencils` e `freq_r314.empirical_from_oracle` compartilham a matriz. `analyze_cartesian` aceita cartesian_error. `analyze_projected` exige a carta original. Somente a Hessiana cartesiana integral autoriza troca direta de massas. O modelo de busca e as sondas parciais permanecem model_only sem limite demonstrado do complemento.
* Usar run.adts/run.results/r314/result.json, progress.json e final/classification.json. Conferir código de saída, protocol, schema Q01-v1, stationary, status empirical_complete, unresolved=0, spectrum_ok, índice, indicadores e guardas eletrônicas. O resultado inclui projected_hessian, chart_Q, massas, samples, audits, intervalos, modos de massa e cartesianos. O indicador empírico não é uma garantia de Weyl. Recusar falha SCF, troca de raiz, veto rígido, instabilidade ou evidência incompleta. A análise eletrônica requer também os checkpoints e Q01_ELECTRONIC.json.
* Para uma direção candidata de índice 1 usar unstable_mode cartesiano normalizado em massa. Escolher o sinal pelo deslocamento relativo do N ao plano H. Preservar numeração. Comparar blocos degenerados por projetor. Uma descida futura exigirá duas orientações e verificação independente de ambos os extremos.

## Pontos de controle

| Caso | Freq. crítica cm⁻¹ | Índice | Novos E/g | Tempo com plan, s |
|---|---:|---:|---:|---:|
| H2 | 5481,244152 | 0 | 7 | 0,081 |
| NH3 gás piramidal | 1411,650158 | 0 | 31 | 1,065 |
| TS NH3 gás | 1081,376757i | 1 | 31 | 1,151 |
| W NH3 aquosa | 1495,836463 | 0 | 31 | 18,564 |
| WT NH3 aquosa | 1227,634615i | 1 | 31 | 17,272 |
| DFT H2O PBE gás, orientação original | 1984,684693 | 0 local | 17 | 16,953 |
| DW H2O PBE aquosa | 1977,500791 | 0 | 21 com OPT | 26,543 |

Nos quatro pontos HF pareados, R22/P01/Q01 consumiram 5/7/7 avaliações em H₂ e 26/29/31 por NH₃. Em H₂, ΔH contra 3N foi 7,48·10⁻⁶, 1,62·10⁻⁵ e 1,25·10⁻⁶ Eh/(bohr² u). A referência radial independente é ainda mais próxima do valor extrapolado. Em NH₃ a matriz da P01 já era adequada. A Q01 adiciona o segundo membro do dupleto crítico sem alterar o espectro nominal. No gás R22 teve menores desvios de H que Q01 nos dois casos de NH₃. Em W a Q01 foi mais próxima. Não inferir ganho de tempo. Usar warmR22/H2 para comparar sem o JIT inicial de 16 s. Pico acumulado máximo 604,73 MiB. O limite inicial foi ampliado de 700 a 850 avaliações para controles de orientação, malhas e DFT aquoso, com 797 tentativas, 795 SCF gravados e duas falhas induzidas.

Checar novamente apenas os controles afetados por mudanças. Mínimos H₂, NH₃ e W, selas TS e WT, rotação/permutação de NH₃ e PBE em água, recusa angular PBE gás, alias, quase linearidade, modo oculto e orçamento insuficiente são os testes mínimos de interface. Não usar Si, SN2 ou HF_TS2 como padrões de sela. Nenhum resultado autoriza inferir mecanismo ou barreira.
