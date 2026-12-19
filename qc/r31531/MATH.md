# R31.5.3.1 • reconstrução local para OPTTS

## Problema e fronteira da prova

Em carta afim massificada fixa R = R₀ + Qq, QᵀMQ = I, escreva f(q) = E(R), g = Qᵀ∇E, H = Qᵀ∇²E Q. A superfície é a do próprio ADTS no protocolo eletrônico fixo. As identidades a seguir valem em aritmética exata. As estimativas condicionais requerem uma bola convexa de regularidade ao longo dos segmentos, a mesma raiz eletrônica, f duas vezes diferenciável com Hessiana L-Lipschitz, erros de gradiente em norma até η e erros escalares de energia até ε. Nem L, η nem ε são garantidos pelo SCF. A escala de pesos do código usa o residual solicitado limitado a [10⁻¹⁰,10⁻⁸] como proxy, 10⁻⁹ nos modelos analíticos. Não é uma conversão demonstrada de residual orbital para erro de força. Uma troca de raiz, singularidade da cavidade ou mudança de posto pode invalidar as hipóteses.

## 1. Reconstrução simétrica local e estabilidade

Para uma secante entre a e b, use comprimento ℓ, ponto médio m, u=(b−a)/ℓ e y=(ĝ(b)−ĝ(a))/ℓ. Pelo teorema fundamental, y é a média de H(a+t(b−a))u mais erro de norma até 2η/ℓ. Logo

    ‖y − H(q)u‖ ≤ 2η/ℓ + L(‖m−q‖ + ℓ/4).

O fator 1/4 é a integral de |t−1/2|. O peso relativo é inversamente proporcional ao quadrado de uma escala deste tipo, com piso e L estimado a partir do defeito observado. Uma sonda central refinada tem ponderação distinta, motivada por cancelamento de primeira ordem. O fator prático 0,05 de sondas não é um limite. São conservadas até min(n+3,12) secantes recentes, inclusive passos recusados com avaliações válidas, removendo comprimentos e sinais abaixo do piso e centros além de 0,65. A memória limitada perde informação de movimentos antigos. Não se extrapola uma secante longa como observação exata.

Com U e Y formados pelas colunas anteriores, W diagonal positiva normalizada, prior simétrico P, A=U√W e R=(Y−PU)√W, resolver entre matrizes simétricas

    min ½‖ΔA−R‖²_F + λ/2 ‖Δ‖²_F,     B=P+Δ.

A memória usa λ=10⁻⁴. Na promoção de uma sonda isolada λ=10⁻⁹. A SVD fina A=VΣTᵀ é truncada em σ > max(10⁻¹⁰,10⁻⁶σ₁), mantendo direções independentes. A prova refere-se ao funcional restrito às colunas direitas T retidas. A parcela perpendicular descartada em R não entra na solução. O posto declarado é o posto do desenho ponderado, não o índice vibracional.

**Proposição.** Para λ>0 existe minimizador único. Com C=RTΣ, D=VᵀC, dᵢ=σᵢ²,

    Kᵢⱼ=(Dᵢⱼ+Dⱼᵢ)/(dᵢ+dⱼ+2λ)
    L₀=(C−VD) diag(1/(dᵢ+2λ))
    Δ=VKVᵀ+L₀Vᵀ+VL₀ᵀ.

**Demonstração.** A segunda variação em Z simétrica é ‖ZVΣ‖²_F+λ‖Z‖²_F, estritamente positiva. A anulação da primeira variação projetada dá ΔG+GΔ+2λΔ=CVᵀ+VCᵀ com G=VΣ²Vᵀ. Projetando nos blocos V,V e V⊥,V obtêm-se as duas expressões acima. O bloco V⊥,V⊥ é zero. A correção tem posto ≤2r e mantém o bloco complementar do prior. Essa propriedade não torna o bloco complementar correto. Não se impõe positividade a uma Hessiana de sela.

**Estabilidade.** Para A e truncamento fixos, considere o operador linear 𝒜(Z)=ZVΣ em matrizes simétricas com produto de Frobenius. A inversão regularizada atua por t/(t²+λ) em cada valor singular t. Como (t−√λ)²≥0, a amplificação do ruído em RT é ≤1/(2√λ). Para H verdadeiro simétrico e N=(Y−HU)√W T, o erro satisfaz

    ‖B−H‖_F ≤ ‖N‖_F/(2√λ) + ‖λ(𝒜*𝒜+λI)⁻¹(H−P)‖_F.

O segundo termo não encolhe no núcleo. Se houver posto completo e σ mínima s>0, ele é ≤λ‖H−P‖_F/(s²+λ). Consistência requer erro e viés tendendo a zero, com excitação suficiente ou prior consistente. Para λ constante e ruído fixo não há consistência assintótica automática. O corte pode ser descontínuo junto ao limiar. A SVD evita a formação de equações normais densas no espaço de n(n+1)/2 incógnitas. Com r pequeno, o armazenamento incremental é O(nr) além do prior e modelo densos O(n²). A fase espectral ainda custa O(n³). A medição de RSS inclui o motor eletrônico.

## 2. Curvatura seletiva e teste independente

A construção inicial usa n avanços de gradiente e um centro. O erro de cada coluna de diferença unilateral é ≤ Lh/2+2η/h. Minimizar esse limite dá h=2√(η/L). O código usa escala inicial 0,1 para L e limita h a [0,0001,0,001]. A assimetria é registrada. A simetrização ortogonal não aumenta o erro de Frobenius para uma matriz verdadeira simétrica. A alternativa central custa 2n. Havendo derivada terceira do gradiente limitada por M, o erro central por direção é ≤Mh²/6+η/h, pela expansão de Taylor com resto. A diferença de h e h/2 dividida por três é indicador assintótico do erro fino, sem garantia de cancelamento em casos de alias. A extrapolação (4Dₕ/₂−Dₕ)/3 remove o termo h² quando há suavidade suficiente. Confronta-se também energia direcional, sujeita a ruído até 4ε/h² para o passo h. Os limiares programados são salvaguardas empíricas. Falha de consistência interrompe a promoção da curvatura.

Os reparos escolhem direção de pequena curvatura, segunda direção negativa inesperada, ou resíduo de secante. Não se refaz automaticamente uma Hessiana inteira. O resíduo Ritz r=Hv−(vᵀHv)v para v unitário dá dist(vᵀHv,spectro(H))≤‖r‖ pela expansão na base própria. Não determina quantos autovalores negativos existem. Pelo princípio minimax, |λᵢ(B)−λᵢ(H)|≤‖B−H‖₂. Um sinal só é robusto contra esse erro fora de seu intervalo. Nenhum desses estimadores substitui Q01, seus estênceis e tolerâncias. Modos degenerados admitem um projetor estável apenas com separação espectral do complemento. A escolha de um vetor dentro do agrupamento continua não única.

## 3. Mérito, trabalho refletido e vales curvos

Para passo p, erro e=‖B−H‖₂ e comprimento d, a integração dos restos fornece

    ‖ĝ(q+p)−ĝ(q)−Bp‖ ≤ 2η+ed+Ld²/2
    |f̂(q+p)−f̂(q)−ĝᵀp−pᵀBp/2| ≤ 2ε+ηd+ed²/2+Ld³/6.

As colunas de erro nos logs são diferenças observadas. Não se conhece e por completo. A redução de Ψ=‖g‖²/2 tem incerteza ≤η(‖ĝ₀‖+‖ĝ₁‖)+η² sob as hipóteses dadas. Próximo de índice um, o passo do ADTS minimiza ‖g+Bp‖ em uma bola. Em base própria pᵢ=−λᵢgᵢ/(λᵢ²+μ), μ≥0 satisfaz complementaridade. A norma decresce com μ. A direção nula não explica um gradiente não nulo, caso em que estacionariedade do residual não implica estacionariedade da energia. O controle f=x+x³/3+y²/2 exibe a falha em x=y=0.

Em índice incorreto o mérito pode subir mesmo em uma trajetória correta. Para modo v fixado no segmento, F=(I−2vvᵀ)g. O trabalho de −F é f(q)−f(q+p)+2(pᵀv)∫vᵀg(q+tp)dt. A regra trapezoidal dá a expressão usada em refinement.py. Sob derivada terceira de f de norma ≤L, o erro de quadratura é ≤Ld³/6, acrescido de 2ε+2ηd nas observações. O campo refletido em geral não é conservativo. A comparação com −Fᵀp e o teste da inclinação final controlam apenas o segmento. Não há prova de descida de uma função global. Em mínimo ou índice múltiplo verificado são comparados os dois sentidos permitidos pela curvatura. No segundo caso seleciona-se uma direção negativa transversal à projeção do modo acompanhado, sem deslocar artificialmente o espectro.

Um preditor ao longo de vale curvo pode gerar grande gradiente normal. Se U contém direções rígidas e Λ seus autovalores, dₙ=−UΛ⁻¹Uᵀg(q+p) anula exatamente a componente rígida do residual linearizado nesse ponto com B fixo. O erro real nessa componente é limitado por (e+L‖p‖)‖dₙ‖ + L‖dₙ‖²/2 + 2η. O corretor é testado na superfície e só substitui o preditor se reduzir a norma. A previsão no quociente refere-se ao preditor. O corretor admite no máximo 4% de aumento na norma do raio, respeitando o limite por átomo. O critério de parada também confronta o deslocamento residual em unidades de curvatura. O controle empírico não elimina erro de modelo em direções ainda não sondadas.

## 4. Convergência local, sob condições explícitas

Suponha uma raiz isolada q* de índice um, menor valor singular da Hessiana ≥m>0, Hessiana L-Lipschitz, eₖ=‖Bₖ−Hₖ‖₂<m, nenhum corte de domínio e passo Newton completo eventualmente aceito. Para a iteração sem corretor adicional, multiplicando qₖ₊₁−q* por Bₖ e integrando g ao longo do segmento até a raiz, segue

    dₖ₊₁ ≤ [eₖ dₖ + L dₖ²/2 + ηₖ]/(m−eₖ),   dₖ=‖qₖ−q*‖.

Para eₖ uniformemente menor que m/2, ηₖ=0 e vizinhança suficientemente pequena, a razão é menor que um. Se eₖ→0 e ηₖ=o(dₖ) há taxa superlinear, e para eₖ=O(dₖ), ηₖ=O(dₖ²) a taxa é quadrática. Um corretor de ordem O(dₖ²) não altera a ordem quadrática. Para passo completo com eₖ→0, ηₖ=o(dₖ), o residual predito tende a zero, o novo residual é o(dₖ), e ρ→1. Isto explica a aceitação local em regime bem resolvido. A execução com regularização fixa, ruído, raio ativo ou degenerescência não garante essas hipóteses. Nenhuma prova de localização global decorre daí.

## 5. Mudança de carta e memória

Nas cartas afins, D=Q₂ᵀMQ₁. Os valores singulares são cossenos dos ângulos principais. Para D=UΣVᵀ, T=UVᵀ minimiza ‖D−T‖_F entre isometrias ortogonais pois maximiza tr(TᵀD)≤tr Σ. Transportar p,g por T e B por TBTᵀ preserva produtos, forma quadrática, espectro e o funcional de secantes quando as bases descrevem o mesmo espaço. Em espaços distintos, ‖T−D‖₂=max|1−σᵢ| e ‖TBTᵀ−DBDᵀ‖₂≤2‖B‖₂‖T−D‖₂. Isto limita a diferença de transportes, não a mudança física de curvatura. O algoritmo rejeita transporte com σ mínima ≤0,95 ou dimensão incompatível. Só retém pares próximos com baixa perda de projeção. Um ajuste anterior reaparece como prior, portanto não há interpretação de observações estatisticamente independentes.

Para coordenadas internas η=φ(q), J=Dφ regular, gη=J⁻ᵀgq e Hη=J⁻ᵀ(Hq−Σᵢgη,ᵢ∇²φᵢ)J⁻¹ por duas aplicações da regra da cadeia. A operação coordinates.memory transforma os dois gradientes nos extremos separadamente. Uma diferença de gradientes isolada não basta, pois os Jacobianos podem diferir. A conexão usa a implementação Wilson Q02.1 com diferenciação central de Jacobianos. A rota molecular principal mantém a carta afim para o modelo e usa o transporte polar. A conversão interna não linear foi testada separadamente sobre modelos locais com gradientes nativos e Hessianas sintéticas.

## 6. Grandes sistemas e validade de subespaço

Com X ortonormal gerado por Krylov a partir do gradiente e D≈HX medido, resolver min ‖g+Dt‖, ‖t‖≤Δ, p=Xt. A Hessiana da função de mínimos quadrados é DᵀD semidefinida positiva, portanto as condições KKT são suficientes. A SVD fornece a solução de norma mínima ou o multiplicador por bisseção, sem formar DᵀD. Se o erro de cada coluna for ≤δ, o erro direcional é ≤√r δ‖t‖. Assim a predição do gradiente tem erro ≤2η+√r δ‖t‖+L‖t‖²/2. A componente perpendicular do residual é incluída no ajuste. Um passo fora de span(X) não tem essa garantia. Comparar o passo restrito com o modelo completado por 0,25 I mede extrapolação potencial. Somente o primeiro é avaliado. A sonda não localiza nem classifica uma sela por si só.
