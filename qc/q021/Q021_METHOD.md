# ADTS R31.4-Q02.1 · Recuperação local de selas

Experimento opt-in sobre 0b92bdb2cae5515b95a8eb92051b0cc2c8966555. A API reside em research/q021 e usa o Session do R12. A escolha de política é explícita. Permanecem inalterados o comando OPTTS, a carteira Q02 e a definição do IRC.

## Modelo, domínio e evidência

Em cada carta ortonormal em massa, R = R₀ + Qq e QᵀMQ = I. Unidades Eh, bohr e u. Usa-se g = QᵀG. A Hessiana B de busca é provisória, mesmo quando veio de pares centrais. A Q01 avalia a geometria real de forma independente, com passo inicial 0,003 bohr√u, estênceis completos em h e h/√2, comparação energia/gradiente e sondas críticas. Exigem-se ||G|| ≤ 10⁻⁵ Eh/bohr, índice 1 resolvido (ctol 10⁻⁶), domínio e integridade de sessão. Um espectro inconclusivo, a diminuição de E ou um passo nulo não certificam uma sela.

A busca molecular também exige ||g|| ≤ 10⁻⁵/(2√max m). Limites de 0,20 bohr/átomo por passo, 0,6 bohr√u por carta, alcance total até 4 bohr√u, separações > 0,35 bohr e resíduo rígido ≤ 10⁻⁷. Os ensaios A/AB fixam uma única carta. Na política curva há nova carta após cada aceitação. As recusas do oráculo propagam. O custo lógico inclui os acertos de disco de cada política e o prefixo histórico quando há um. As chamadas novas e as tentativas interrompidas são contabilizadas à parte.

## A · Região de confiança elíptica

A matriz de Wilson J = ∂z/∂q contém distâncias, ângulos escalados por √(r₁r₂), dois componentes de flexão no limite linear e seno/cosseno das torções escalados pela ligação central. Fixam-se grafo, escalas e pesos na origem da carta. Ligação quando r < 1,28 vezes a soma l dos raios ou quando está na dupla de troca da SN2. Pesos empíricos 1, 0,18, 0,012 e 0,025 logistic((1,6l−r)/0,6) para ligações, flexões, torções e demais contatos, respectivamente. As duas coordenadas periódicas evitam o corte em ±π. O limiar angular é 0,05 no seno. A variante não linear recusa flexão linear. A carta fixa recusa mudança das primitivas.

Para clip espectral em [0,1 ‥ 10], d graus de liberdade, B = V diag(λ)Vᵀ e a = max(|λ|,10⁻⁵), usam-se

    D = Jᵀ diag(k) J
    Wc = clip(D / max(tr(D)/d, 10⁻¹²))
    Ws = clip(V diag(√(a/mediana(a))) Vᵀ)
    W = clip((Wc + Ws)/2)

Sem geometria Wc = I. Mantém-se C = I no mérito. Não há ajuste nos conjuntos reservados. O subproblema minimiza ||C^½(g+Bp)||²/2 sob pᵀWp ≤ Δ². Com W = LLᵀ, C = RᵀR, RBL⁻ᵀ = UΣVᵀ, usa-se

    p = −L⁻ᵀ V diag(σ/(σ²+μ)) UᵀRg

No interior usa-se pseudoinversa com limiar d ε σmax. Na fronteira, bisseção da norma, μ ≥ 0. Verificam-se KKT e complementaridade escalados até 10⁻¹⁰ e viabilidade relativa até 10⁻¹² antes dos cortes físicos. Estes e a correção transversal podem afastar o passo do ótimo do subproblema. Em posto pleno e interior comum utiliza-se a aritmética espectral da Q02 apenas quando coincide com a solução e passa nos resíduos. O mesmo ponto pode então ser lido do disco com chave exata.

O mérito local é ||g||²/2, com W fixa por tentativa. Recalcula-se pred = (||g||²−||g+Bp_ef||²)/2. Com redução positiva resolvida, aceita-se razão medida/predita > 0,1. A rejeição contrai por 0,4, a razão < 0,25 aceita contrai por 0,65 e razão > 0,75 perto da fronteira permite fator 1,6. A atualização simétrica indefinida Bofill conserva a secante quando resolvida. A classificação permanece independente do índice do modelo.

## AB · Modo e resposta transversal

Projeta-se o modo anterior e o vetor químico orientado com peso 0,5 no bloco inferior de largura 10⁻⁴. Registram-se gap, projeções, Rayleigh e resíduo do próprio modelo. Uma matriz química nunca determina a frequência. Para a SN2 os rótulos são C1, H2–4, Cl5 no lado −z e Cl6 no lado +z. O prior é a derivada de r15−r16. No certificado medem-se separadamente dr15 e dr16 e exige-se produto negativo. A identidade adicional usa Kabsch próprio sem permutação, distância ≤ 0,002 bohr√u, energia ≤ 10⁻⁶ Eh, sobreposição em massa ≥ 0,99 e |δν| ≤ max(1 cm⁻¹,0,001|ν|). O campo inversion herdado do avaliador de NH₃ não entra no teste SN2.

Para v unitário, U base ortogonal transversal, K=UᵀBU, c=UᵀBv e b=K⁻¹Uᵀg, exige-se K > 10⁻⁶I e α = vᵀBv−cᵀK⁻¹c < −10⁻⁶. Então t=−(vᵀg−cᵀb)/α e p=tv−U(b+tK⁻¹c). A reta relaxada pode ser intersectada com a elipse. O passo só é usado se factível e se o resíduo modelado não exceder o de A em mais de 5% mais 10⁻¹³. Para v autovetor isolado c é numericamente nulo. A eliminação sozinha não corrige curvatura não linear.

Se há veto, índice um separado e componente rígida ≥ 25% de ||g||, admite-se até duas correções no subespaço S de λ > max(0,01,4|λmin|). Subtrai-se S(SᵀBS)⁻¹Sᵀg_trial, recorta-se na elipse, limita-se a variação a 30% do passo e exige-se pelo menos 25% da previsão inicial. O preditor corrigido inclui SSᵀ(g_trial−g−Bp) medido na tentativa anterior. Só outra avaliação pode aceitar o novo ponto. G1/pilot.json registra o precursor e G1/locked_metric.py a versão do teste sintético.

## C · Retração no espaço de internas e continuação

O diagnóstico de HF_TS2 motivou separar alongamentos e flexões das torções. Para os seletores ponderados R (ligações e flexões) e D (demais linhas), L₀=(RJ)⁺R, N base do núcleo de RJ. Constrói-se

    L = L₀ + N(DJN)⁺ D (I−JL₀)
    η(q) = L[z(R₀+Qq)−z(R₀)],   A(q)=∂η/∂q,   A(0)=I.

A inversão usa SVD amortecida (10⁻¹²), até dez iterações, redução do resíduo, erro < 10⁻¹² e valores singulares de A em [0,5 ‥ 2]. Guardam-se o desvio redundante e o passo realizado. A regra da cadeia dá gη=A⁻ᵀgq e Bq=AᵀBηA+Σᵢgηᵢ∇²ηᵢ. Diferencia-se apenas o Jacobiano geométrico (±2×10⁻⁵). Retira-se a conexão na origem e soma-se no destino após Bofill em η. Com T=Q₀ᵀMQ₁, transporta-se o modelo por TᵀBqT+0,25(I−TᵀT) positivo na parcela perdida, se σmin(T)>0,85. Trata-se de aproximação entre cartas. Testes FD e covariância em G3/chart_test.json. A superfície analítica G3/retraction_ablation.json é construída quadrática nas próprias internas e favorece a retração.

Após duas recusas consecutivas, uma tentativa opcional fixa vᵀ(η−η₀)=s, relaxa Uᵀgη e procura o máximo via λ=vᵀgη e secante protegida. Interrompe com K indefinida, falta de bracket ou ramo perdido. No experimento curvo o alcance é 0,08 e o deslocamento por microetapa ≤ 0,04. A ablação ABC em G1 usa a carta linear e alcance até min(0,5,5Δ₀). Uma semente continuada precisa dos mesmos testes. O algoritmo não altera a integração IRC.

## Fundamentação

O acervo R01–R08 motiva coordenadas redundantes e pré-condicionamento, em particular Bakken e Helgaker (10.1063/1.1515483), precondicionadores moleculares (10.1038/s41598-018-32105-x) e Sella (10.1021/acs.jctc.2c00395). Região de confiança segundo Moré e Sorensen (10.1137/0904038), atualização de Bofill (1994) herdada da Q02 e continuação local inspirada em R18. Os pesos, a inversa hierárquica, os disparadores e os limites de busca são escolhas experimentais desta campanha. Sem alegação de convergência global ou de estabilidade eletrônica.
