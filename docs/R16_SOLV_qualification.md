# ADTS-SOLV | Qualificação científica R16
**14/12/2026 — decisão de liberação: NOT_QUALIFIED_FOR_PRODUCTION**

## Escopo e rastreabilidade
Validação exclusiva do solvente nativo R16 (v0.28), sem alteração do código do motor. Os 212 arquivos Python comparados com o ZIP de referência são idênticos (ver `proveniencia.json`). Numba real, NumPy 2.3.5, SciPy 1.17.0, Numba 0.65.1, CPU limitada a 4 núcleos equivalentes e 4 GiB no ambiente local. Execuções com diferentes números de threads e concorrência: os tempos desta campanha não são um benchmark controlado de desempenho.

## 1. Sistema de estudo
Fragmentos do RC da Rota C, em geometria fixa: Si(OH)4, neutro (33 funções STO-3G), e [SiO(OH)3]−, singlete (32 funções STO-3G). Índices 1-based: neutro 1–8, 16; ânion 9–15, 17. Os fragmentos não foram reotimizados. SCF nativo HF/STO-3G, Cholesky 1e-9, água ε=78,4, GC2/350, raios históricos. O teste de solvente usa a densidade total convergida e congelada. Para rotação ativa Q, os centros são rotacionados por Q e cada bloco p é transformado por Q; D' = T D T^T. O gradiente é reconduzido à orientação inicial. Uma rotação não caracteriza todos os casos possíveis. O gradiente testado é a derivada explícita da energia do solvente, não o gradiente molecular total. Diferença finita central direcional com deslocamento 1e-4 bohr.

| Sistema | E gas (Eh) | E solução (Eh) | ΔE fixo (kcal/mol) |
|---|---:|---:|---:|
| H3SiO4− | -582.5638427391852 | -582.6895155044689 | -78.86085 |
| H4SiO4 | -583.3617479365903 | -583.3905634818340 | -18.08203 |

## 2. Discretização, estabilidade e derivadas
| Sistema | GC1 200 | GC2 350 | GC2 590 | GC2 974 |
|---|---:|---:|---:|---:|
| H3SiO4− | 8.30567e-4 | 3.10586e-4 | 7.91674e-5 | 4.95696e-5 |
| H4SiO4 | 8.42141e-4 | 3.51315e-4 | 1.71043e-4 | Não testado |

Unidade Eh/bohr, discrepância máxima de componente por rotação. Meta proposta 1e-5 Eh/bohr: ambos reprovados. No ânion, 590→974 altera a energia de polarização em 0.07215 kcal/mol e o gradiente em 3.40121e-5 Eh/bohr. A convergência em energia não assegura convergência de força.

Diferença finita direcional: 2.57635e-10 (ânion), 2.12658e-11 (neutro) Eh/bohr. Translação e resíduo passam a meta no conjunto. Teste Si/O com 42 AOs, 6-31+G(d,p)-6d, 110 pontos, densidade sintética simétrica, não autoconsistente: diferença máxima FD 3.10316e-8 Eh/bohr; translação 1.24900e-16 Eh/bohr. Este último não certifica DFT ou a base difusa completa em um silicato aniônico.

Solver: a tentativa automática em cavidades maiores (974 no ânion e 590 no éter) passou para CG, com tempo excessivo. Interrompida e retomada com solver denso onde coube na memória; resultados completos preservados, sem alteração de tolerância ou de PES. O neutro em 974 não foi executado para limitar memória. Não há comparação de desempenho NPAD nesta campanha.

## 3. Sensibilidade dos raios
Polarização com D fixa, GC2/350, todos os demais parâmetros fixos. Não é ajuste experimental.
| Raio Si (Å) | H3SiO4− (kcal/mol) | H4SiO4 (kcal/mol) |
|---|---:|---:|
| 2.10 | -81.22976 | -19.20901 |
| 2.30 | -80.20557 | -17.61556 |
| 2.47 | -78.62819 | -16.46799 |
Mudanças de +2.60 e +2.74 kcal/mol, respectivamente, entre extremos. SMD tem raios diferentes, calibrados junto com outro protocolo de eletrostática e CDS. Não há justificativa para trocar o raio padrão só por essa comparação. Nenhum parâmetro alterado.

## 4. Validação externa piloto do SASA
Os 3 coeficientes H/C/O vieram do ajuste R16 a quatro moléculas. Foram congelados antes de executar cinco novas moléculas. HF/STO-3G, GC2/590, geometrias aproximadas RDKit ETKDG/UFF (semente 2026), 1 M→1 M, sem relaxação geométrica/termo térmico. Referência FreeSolv v0.52, DOI original de cada dado em `neutros.json`. Resultado MAE 1.12585 → 0.47859 kcal/mol; RMSE 1.38573 → 0.64902. Incluindo formaldeído, teste anterior da R16, MAE 0.96168 → 0.55944. Os coeficientes pioram a previsão de etanol e formaldeído; apenas cinco novas moléculas, sem silício, sem íons. Nenhum coeficiente ativado. Sem recalibração usando o conjunto de teste.

## 5. Referências químicas adicionais
Sander 2023, DOI 10.5194/acp-23-10901-2023. Para Hcp em mol m^-3 Pa^-1, Kc = Hcp RT e ΔG° = -RT ln(Kc) na convenção ideal de mesma concentração gasosa e líquida. Trimetilsilanol: Hcp=0.07 a 298.15 K (Xu & Kropscott 2014, 10.1002/ETC.2754, medida), ΔG≈-3.055 kcal/mol. Dimetilsilanodiol: Hcp=2800 a 293 K (Xu & Kropscott 2012, 10.1021/AC202953T, medida), ΔG≈-9.162. Tetrametilsilano: Hcp=2.3e-6 a 298.15 K, estimativa pressão de vapor/solubilidade, não medida direta, ΔG≈+3.061. Não calculados pelo ADTS nesta campanha; candidatos a benchmark, não parâmetros de produção. Não tratar dado a 293 K como dado a 298 K.

Ciclo aquoso eletricamente balanceado: H4SiO4 + OH− → H3SiO4− + H2O. pKa≈9.5 (doi:10.1029/2002RG000118), pKw≈14 a 298.15 K: ΔG°≈−6.14 kcal/mol com atividade padrão da água líquida, ≈−8.52 com água em convenção ideal 1 M (aproximação de conversão). Resultado eletrônico HF/STO-3G/GC2-350: ΔE gas=-67.70929, ΔE solução=-31.42440 e diferença=+36.28489 kcal/mol. A grande discrepância de ΔE solução com ΔG experimental NÃO identifica erro exclusivo de solvente: falta base difusa/DFT, otimização, ZPE, correções térmicas, estado-padrão e eventual hidratação explícita. Não ajustar raios para cancelar erros eletrônicos. Sefcik & Goddard (2001), GCA 65, 4435–4443, DOI 10.1016/S0016-7037(01)00739-6, fornece referência de desprotonação/coordenação, não uma coleção de energias experimentais de hidratação absoluta do silicato.

MNSOL 2012 (https://comp.chem.umn.edu/mnsol/; DOI 10.13020/3eks-j059) é disponibilizada sem custo para uso acadêmico e sem fins lucrativos, comercial exige licença. O arquivo integral não foi recuperado neste ambiente (DOI indisponível via navegador de pesquisa e container sem resolução DNS externa). Não se redistribui a base. Os resultados atuais não calibram Si/O aniônicos.

## 6. Decisão e próximos critérios
- Interface Water e consistência analítica demonstradas no domínio testado. Nenhuma alteração do SCF, BFE, motor, perfis, ou GitHub.
- GC2/590 e GC2/974 não passam a meta de erro angular. Manter GC1 como referência histórica e GC2 como opção experimental. Não usar nenhuma delas como certificação de TS, nem mudar perfil durante uma trajetória.
- Tratar primeiro a quadratura e largura de exposição (varredura controlada 0.25/0.35/0.50 bohr, densidade real, múltiplas orientações e geometrias ao longo da reação). Não aumentar pontos indefinidamente; medir custo e estabilidade. Se houver proposta de grade solidária à molécula, diferenciar a resposta da orientação e tratar degenerescências, não apenas rotacionar a cavidade.
- Depois congelar a discretização, obter dados experimentais adequados com referências primárias e protocolo de estado-padrão, testar múltiplos raios e contribuições não eletrostáticas em conjuntos separados por classe química. Não calibrar o solvente com HF/STO-3G para usá-lo automaticamente em PBE0/difusa. Incluir compostos Si-O neutros/aniônicos e ciclo de desprotonação com água e tratamento consistente de hidratação explícita quando necessário. Comparar em geometrias e teorias equivalentes com referência externa, não como backend obrigatório.
- Final: PBE0/6-31+G(d,p)-6d, RC/PC, perfis e gradientes completos, continuidade da PES e benchmark NPAD. Só promover padrão após evidência positiva. A meta de precisão e generalização é específica do projeto, não certificação universal.

## 7. Reproduzir offline
Extrair o pacote e o motor v0.28 R16, usar seu Python privado ou ambiente com NumPy/SciPy/Numba/threadpoolctl, e RDKit apenas para gerar geometrias de neutros. `PYTHONPATH` aponta para a pasta R12 do motor de referência. Executar em diretório com scratch e memória adequados; não submeter a Rota C completa como primeiro teste. O comando de qualificação retorna 2 se os gates não passam (esperado nesta revisão).

```bash
export PYTHONPATH=/caminho/ADTS/R12
export NUMBA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=4
python qualificar_silicato.py RC_privado.xyz silicatos_reexecucao.json
python testar_previsao.py R16_pilot.json neutros_reexecucao.json
python testar_sio_difusa.py --output sio_difusa_reexecucao.json
python ciclo_acido.py
python referencias.py
python verificar_qualificacao.py
```
O avaliador lê os resultados com os nomes originais, preservados no pacote; para avaliar reexecuções, copiar os JSONs de reexecução para esses nomes em outro diretório. Os scripts de silicato e neutros retomam um arquivo de saída existente, pulando casos registrados. `RC_privado.xyz` e dados de fragmentos são material da pesquisa; não publicar sem autorização. Os dados experimentais públicos utilizados são um subconjunto pequeno, com origem registrada. Nenhuma distribuição nova do motor é necessária nesta etapa.
