# SC01 · ADTS-SOLV Water experimental

## Como usar

Com o ambiente Python da R31.2, na raiz do repositório, execute em uma saída nova

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=2
python engine/R12/run_sc01.py qc/sc01/inputs/Si_HF_590.inp --plan
python engine/R12/run_sc01.py qc/sc01/inputs/Si_HF_590.inp --output-dir resultado_sc01
```

O launcher explícito seleciona SC01 para entradas Water-GC2 e Water-GC2-Tight. A contagem de nós vem do input. Os launchers históricos conservam seus perfis. Para reproduzir a candidata anterior, use run_r313.py. Para a identidade binária histórica, use o overlay original com a base exata citada no manifesto. As versões antigas dos checkpoints devem ficar em diretórios separados. A identidade inclui fontes, bibliotecas, elementos na ordem do input, base, configurações, backend, versão do referencial e da superfície. A memória orbital usa coordenadas moleculares. Os checkpoints e gradientes finais usam as coordenadas do laboratório. Eventos eletrônicos intermediários referem-se às coordenadas moleculares. Não se exportam pivôs dessas coordenadas como âncoras de laboratório.

O perfil cobre equilíbrio estático, água contínua isotrópica, ε = 78,4, singletes restritos em HF ou PBE/PBE0 com quadratura XC Lebedev, cavidade com raios piloto do ADTS, larguras constantes, sem triagem adicional das derivadas ou pivôs externos. Gás segue R31.2. A contribuição não polar está desligada. Não se ajustaram raios, dispersão soluto-solvente nem termos de cavitação. Energias verticais não incluem relaxação, termos térmicos ou escolha de estado padrão e não são energias livres experimentais. Sem equivalência a IEF-PCM ou SMD.

## P0 · Coordenadas que respeitam permutações

A candidata anterior usava uma tríade rotulada congelada. Na sessão f5cad8b7-0858-4e2b-b040-9761587fd957, seq. 914, a mesma geometria com os grupos OH renumerados deu gradientes diferentes. A solução abaixo é uma derivação própria para grades com simetria cúbica. A propriedade necessária é unicidade **módulo o grupo da grade**. Assim uma permutação das colunas cartesianas acompanhada de mudanças de sinais permuta nós e pesos de Lebedev. As funções cartesianas s/p/d, seus índices e sinais também se transformam dentro do mesmo conjunto. Aritmética finita, pivôs adaptativos e convergência SCF ainda requerem testes.

Sejam X as coordenadas em linhas, Z = X − média(X), A = ZᵀT, A = UH a decomposição polar fina e H positiva definida. Calculamos U = L Vᵀ por SVD fina A = L diag(s) Vᵀ, sem ordenar eixos por momentos de inércia. A matriz T de contrastes depende da composição apenas. Usamos a primeira classe de elementos com 4, 3 ou 2 membros, nessa prioridade, preferindo elemento pesado e depois símbolo em ordem alfabética. Os demais centros recebem coeficientes zero, exceto no caso com dois membros.

* Quatro membros, por exemplo os oxigênios de Si(OH)₄. As linhas de T são (1,1,1), (1,−1,−1), (−1,1,−1), (−1,−1,1) divididas por dois. B = U. Toda permutação dos vértices do tetraedro age por uma matriz de permutação com sinais. Aceitamos ambas as paridades da base cartesiana. Forçar determinante positivo por troca de um vetor singular introduziria uma escolha ambígua.
* Três membros, por exemplo os H de NH₃ ou CH₃Cl₂⁻. Use os contrastes T₃ = [(1,−1,0)/√2, (1,1,−2)/√6] em colunas, N = u₁ × u₂ e B = [U,N] R com R de linhas T₃[:,2]ᵀ, −T₃[:,1]ᵀ e (1,1,1)/√3 em notação de base 1. Para permutação P, a ação planar O = T₃ᵀPᵀT₃ satisfaz OJ = det(O) JO, onde J é a rotação de um quarto de volta. Segue B′ = det(P) BPᵀ. A normal permanece definida mesmo em NH₃ planar.
* Dois membros e pelo menos outro centro. Use o contraste (1,−1)/√2 e a diferença entre os centroides do par e do restante, completando B pela normal. Trocar o par troca os sinais dos eixos 1 e 3.

Cada avaliação usa Y = ZB(X). O referencial independe da pose inicial. A rotação própria Q à esquerda de A leva B em QB, cancelando a rotação das coordenadas. O domínio exige s mínimo ≥ 0,35 bohr em todos os pontos. Fora dele, inclusive moléculas lineares, classes ausentes ou tetraedros achatados, a avaliação é recusada explicitamente. Não há troca de carta. Classes definidas por elemento podem restringir composições complexas. A construção não garante uma solução SCF única em presença de múltiplas raízes.

Para diferenciar, dU = (I−UUᵀ)dA H⁻¹ + UΩ, com HΩ + ΩH = UᵀdA − dAᵀU. O adjunto usa os denominadores sᵢ+sⱼ, regulares em empates positivos. Para G = ∂E/∂Y, o termo direto é GBᵀ e o adjunto de B é ZᵀG. Desfaça R e a normal pela regra do produto vetorial. Dado o adjunto F de U, defina M = UᵀF e resolva HΛ+ΛH = M−Mᵀ. O adjunto de A é UΛ+(F−UM)H⁻¹. Some T vezes sua transposta ao termo direto e aplique o adjunto da centralização. Cada componente do gradiente passa pela mesma transformação. Não há projeção posterior de torque. A Hessiana numérica diferencia o gradiente transportado, incluindo a contribuição da segunda derivada do referencial.

## P1 · Superfície GC2 com regularização independente da malha

Esta extensão retém os centros pᵢ = Y_A+r_A uᵢ, as gaussianas, o núcleo de Coulomb, a normalização esférica e o solver variacional do ADTS. Unidades atômicas. Cada peso positivo aᵢ = wᵢ/4π integra na esfera normalizada. No GC2 original, a largura varia com √wᵢ. Isso muda a regularização quando muda n. Aqui σᵢ = η r_A, η = 0,075 fixo. O núcleo é Kᵢⱼ = erf(dᵢⱼ / √(2(σᵢ²+σⱼ²))) / dᵢⱼ com limite contínuo nos centros coincidentes.

Na esfera unitária calcule cᵢ = [erf(1/(√2η)) − (K a)ᵢ]/aᵢ. Rejeite pesos inválidos ou cᵢ ≤ 0. Em vez de dividir também o termo próprio de K por Wᵢ, use

    A = K + diag(cᵢ / (r_A Wᵢ))

Assim o termo local discreto tem forma de penalidade sobre a densidade de carga. De fato, para qᵢ = aᵢ ρᵢ, a soma quadrática local é Σ aᵢ(cᵢ aᵢ)ρᵢ²/(r_A Wᵢ). A quantidade cᵢ aᵢ tende a um defeito de normalização independente da regra. O termo próprio já pertence ao núcleo regular. K é Gram coulombiana de gaussianas e a penalidade positiva implica A simétrica definida positiva. Na esfera sem oclusão, A a = v₀ e a energia central reproduz Born à precisão de erf(1/(√2η)). Essa normalização não fixa a resposta multipolar.

O perfil de exposição é uma aproximação local de interface plana. A convolução de uma CDF normal de largura b = 0,25 bohr com a projeção normal da gaussiana de carga dá hᵢ = √(b²+σᵢ²). Usamos uma distância suavizada sem singularidade no centro. Para B diferente do proprietário A,

    dᵢB = √(|pᵢ−Y_B|²+hᵢ²)
    zᵢB = (dᵢB − √(r_B²+hᵢ²))/hᵢ
    Wᵢ = δ + (1−δ) Π_B Φ(zᵢB),   δ = 10⁻¹⁰
    dWᵢ = (Wᵢ−δ) Σ_B [φ(zᵢB)/Φ(zᵢB)] (pᵢ−Y_B)·(dY_A−dY_B)/(hᵢ dᵢB)

Φ e φ são a CDF e a densidade normal padrão. A suavização radial e o produto de exposições são hipóteses do perfil, não uma integração exata da interseção de várias esferas. Não se apagam pontos. Os raios, as larguras e a malha são constantes ao longo da trajetória.

## P2 · Energia, resposta e custo

Com f = 1−1/ε, v = Vn + W_AO:D e densidade total simétrica D, a energia estacionária minimiza L = vᵀq + qᵀAq/(2f). A solução Aq = −fv dá Epol = vᵀq/2. A contribuição ao Fock é W_AOᵀq, com os elementos fora da diagonal contados duas vezes ao contrair contra D triangular. O gradiente explícito a D fixo é qᵀdv + qᵀ(dK)q/(2f) − Σ qᵢ² cᵢ dWᵢ/(2 f r_A Wᵢ²). Para ε=1 no núcleo, a resposta é zero. O gradiente SCF inclui os demais termos do motor, inclusive Pulay e XC. A rotina de pares soma as duas contribuições simétricas por linha e omite pares do mesmo proprietário cuja distância é fixa. A expansão em distância pequena evita cancelamento. Nenhuma alteração nas integrais bielectrônicas ou no OPTTS.

No solver denso, S = diag(A)⁻¹ᐟ², (SAS)y = −Sfv e q = Sy. O resíduo é avaliado na equação original. A escala computacional não altera a derivada estacionária. CG conserva seu precondicionador de Jacobi. A transformação de coordenadas custa O(N), a montagem e o gradiente de pares O(M²), a fatoração densa O(M³) e a memória densa O(M²), com M = N n. O tensor de potenciais permanece em disco O(M N_AO²). O perfil não resolve a escalabilidade de moléculas grandes. Um SCF por avaliação nova, sem média de SCFs.

## Referências e escopo

York e Karplus, [J. Phys. Chem. A 103 (1999)](https://doi.org/10.1021/jp992097l), discretização gaussiana e normalização. Lange e Herbert, [J. Chem. Phys. 133 (2010)](https://doi.org/10.1063/1.3511297), superfície suave e consistência de derivadas. A escolha da carta, sua derivação, a largura relativa, a penalidade e a exposição descritas acima são propostas desta intervenção. A física é a do condutor escalado. A calibração termodinâmica permanece aberta.

## Qualificação dirigida e decisão

Manter experimental. Para as geometrias avaliadas, 590 pontos por átomo é a resolução operacional de triagem. Confirmar energias relativas e gradientes em 974 pontos com um novo protocolo. Não trocar n durante uma trajetória. Estes pares de grades medem sensibilidade local, sem estimativa rigorosa de erro no limite contínuo.

|Ensaio|Antes, R31.3 com tríade|SC01|
|---|---:|---:|
|Permutação p2 Si A HF 974, máximo atômico em Eh/bohr|4,55514e−5|1,09617e−13|
|Permutação p2 Si B HF 590, mesma unidade|1,57285e−4|2,74883e−12|
|Si A HF 590→974, mesma unidade|2,49375e−4|5,66578e−7|
|Si B HF 590→974, mesma unidade|não medido|1,52078e−6|
|H₂O HF 590→974, mesma unidade|1,38001e−5|2,47798e−9|

Os quatro CSV históricos em qc/sc01/evidence foram conferidos contra o manifesto local da sessão, seq. 920. A campanha de 24 pares não foi repetida. Foram 73 SCF em 31 execuções dirigidas na variante final, incluindo o controle em gás. Contabilizam-se à parte 12 ENGRAD de desenvolvimento, oito de custo, incluindo os dois aquecimentos, e 31 avaliações na otimização. Testes de campo a densidade fixa não são SCF. As tabelas identificam as duas alternativas descartadas. A primeira, η = 0,10 e h = b, deixou erro de 2,145 kcal/mol na esfera a 0,75 R. Com η = 0,075 e h = b, Si B ainda reprovou com 1,67148e−5 Eh/bohr. A convolução local de largura h resolveu essa reprovação no conjunto selecionado. A largura é escolha experimental de regularização, sem ajuste de hidratação. Não interpretar a quase coincidência da energia esférica a 0,75 R como validação independente.

- Cinco permutações, cinco rotações com translação e duas chegadas à mesma geometria por outro início, incluindo Si B. Máximos de Δg de 2,75e−12, 7,48e−9 e 3,40e−9 Eh/bohr, respectivamente. Os gradientes foram reordenados para os mesmos átomos, sem ajuste de torque. Os pontos deslocados ao redor das geometrias simétricas e os testes da carta com todas as permutações do grupo cobrem a vizinhança do empate. Não cobrem todas as deformações possíveis.
- Duas direções, uma de par atômico e uma aleatória com translação removida, passos centrais de 3e−4 e 1e−4 bohr por direção em cinco sistemas. Maior erro 9,93e−8 Eh/bohr arredondado para cima. SP e ENGRAD independentes deram a mesma energia na precisão registrada. Na SN2 o posto foi 839 nos pontos medidos. Não há evidência de sela para a SN2 nesta intervenção.
- O desvio da diferença vertical E(B)−E(A) entre grades foi 0,000146 kcal/mol. Não é uma barreira. Em H₂O/PBE o refinamento XC (75,41)→(100,65) mudou o gradiente em 8,07e−6 Eh/bohr, contra 2,46e−9 ao mudar apenas a superfície. A precisão eletrônica pode limitar o resultado antes da cavidade.
- Teste AO de H₂O com densidade sintética e perturbação simétrica, erro na derivada de Fock 2,96e−12. O número de condição da matriz densa caiu de 2,23e10 para 30,34 após escala nesse teste. A solução CG foi comparada ao solver denso. O caso ε=1 zerou o termo de reação. Em água, máximos da norma da soma de gradientes 1,15e−17 Eh/bohr e do torque 5,53e−17 Eh. O controle gasoso preservou a energia congelada de Si A.
- NH₃ HF/590, mínimo obtido por OPT, E = −55,46652468513307 Eh, norma do gradiente 9,30309e−9 Eh/bohr, seis frequências positivas e nenhuma quase nula. A classificação nativa usou passos de 0,003 e 0,0015 e assimetrias de 2,73e−6 e 1,42e−6 na representação projetada. A matriz projetada 6×6 e a carta 12×6 dividem o mesmo .hess. Os autovalores, modos e a métrica de massa foram conferidos na saída. O OPTTS permanece intacto.
- Custo em Si A HF/974, duas threads, mesma máquina e processo, uma inicialização descartada por versão e três medições em ordem alternada, sem reutilizar checkpoints. Mediana e desvio padrão amostral em segundos, R31.2 30,032 e 0,997, SC01 23,579 e 0,505. Pico do processo conjunto 1859660 KiB. Redução observada de 21,5% neste par, com a mesma base e tolerâncias, operadores de solvatação distintos. Não isola o ganho de ERI nem garante aceleração em outras moléculas. Os tempos das tentativas preliminares incluem JIT e concorrência com testes auxiliares e não entram na comparação.

### Limite físico

Em esfera de raio a = 3 bohr, carga +1 deslocada d = ta, a referência dielétrica é a expansão multipolar da solução da equação de Laplace com continuidade do potencial e do deslocamento elétrico normal na fronteira.

    E = −Σₗ [(ε−1)(l+1)/(l+ε(l+1))] t^(2l)/(2a)

O teste diferencia a série em d e usa 256 termos. O erro é inferior a 2e−16 Eh no centro. Em 974 pontos, o erro de energia a t = 0,75 é −0,00113 kcal/mol, mas a derivada ainda difere em 0,00619 Eh/bohr. Em t = 0,85 a energia erra +11,78 kcal/mol e a derivada +0,24046 Eh/bohr. A carga perto da interface exige cautela. A regularização e a aproximação de condutor escalado não reproduzem a solução dielétrica geral. Em Si A HF/974, a estabilização vertical mudou de −65,04 para −70,81 kJ/mol. Essa mudança requer referência físico-química independente antes de uso quantitativo. Não há recomendação de release.

### Reproduzir e auditar

Em uma pasta de saída inédita fora do checkout, execute os comandos de SC01_MANIFEST.json. A fase all executa first, checks, validation, xc e cost. A fase smoke deve ser executada depois da aprovação dos testes selecionados. O resumo final lê os checkpoints, confere hashes e confronta posições, energias, vetores, derivadas e fechamentos. Os testes da carta usam funções artificiais. Os arquivos brutos em sc01_runs incluem os dois pilotos, registros da variante final, insumos, trajetórias, resultados, logs e checkpoints. Os pilotos são históricos e não são reexecutados por all. O manifesto da entrega externa resolve o identificador do próprio commit. A referência interna usa a revisão que contém o arquivo, evitando uma dependência circular do hash.
