# ADTS 0.33 — R21-MATH | Motor matemático molecular

14 dezembro 2026 · edição de desenvolvimento, não versão pública 0.27. Base R20 preservada. O R21 usa o motor eletrônico e gradiente R20; não modifica o modelo de solvatação, HF/PBE/PBE0, grade DFT, SCF ou integrais. A etapa 4 ainda requer qualificação adicional.

## 1. Contrato científico

O oráculo fornece energia E (Eh) e gradiente cartesiano g (Eh/bohr) autoconsistentes. O algoritmo nuclear opera em coordenadas ponderadas por massas: x = x0 + Qq, Q = M^(-1/2)V, em que V contém a base ortonormal do complemento das translações e rotações ponderadas. Q^T M Q = I. A dimensão é 3N-6 para moléculas não lineares e 3N-5 para lineares, dentro da tolerância de posto. A carta é fixa localmente; deslocamentos grandes e mudanças de linearidade exigem qualificação adicional. O gradiente reduzido é Q^T g. O critério final usa a norma cartesiana completa, sem remover artificialmente força ou torque residual.

O precondicionador de pares é H0 = 0.06 I + sum_ij w_ij b_ij b_ij^T, b_ij = d(r_ij)/dq, w_ij = 0.65 exp[-0.7 max(0,r_ij-1.5)]. É uma métrica positiva heurística, não um potencial adicional. Inclui pares interfragmentos. O raio inicial padrão é 0.3 em bohr sqrt(amu), limite local 6 e passo por átomo limitado a 0.20 bohr em OPT/OPTTS. Não é implementação completa de coordenadas internas redundantes.

## 2. Mínimos e selas

`molecular_math_r21.py`: minimização por BFGS amortecido de Powell e região de confiança (equação secular espectral). Aceitação pela razão entre redução verdadeira de E e redução prevista pelo modelo quadrático. Para selas, obtém produtos Hv ≈ [g(q+hv)-g(q-hv)]/(2h) em um subespaço de Krylov ortogonalizado; política automática: até seis direções se d<=8 e quatro para d>8, nunca mais que d. O número explícito é configurável (1–32). Registra menor valor de Ritz e resíduo, que não certificam o espectro completo.

Construção simétrica de baixa ordem: D=Y-H0 U, H=H0+D U^T+U D^T-U sym(U^T D) U^T. U reúne direções ortonormais e Y produtos Hessiana-vetor. Usa secantes locais normalizadas, SVD com corte relativo 1e-3 e atualização Bofill (combinação PSB/SR1) para estimar curvatura. Na região de índice modelado 1, reflete a componente do gradiente ao longo do menor modo e resolve o problema de passo com |H| regularizado; aceita pelo mérito residual 1/2||g||². Fora dessa região, usa trabalho refletido local como heurística de exploração limitada. Em rejeições repetidas, reconstrói subespaço. Não há garantia de encontrar a sela pretendida ou a menor barreira. As avaliações aceitas e rejeitadas são reais, não estimativas substitutas.

`vibrations_r21.py`: se norma cartesiana > gtol, não calcula Hessiana automaticamente ao concluir OPT/OPTTS; registra índice desconhecido e status inconclusivo. FREQ explícito é exceção e calcula frequências também em pontos não estacionários, identificando-os. Se estacionário, constrói duas Hessianas numéricas independentes na carta de massas em h e h/2. Custo nominal 4d gradientes. O limiar de classificação é max(ctol, 2||H_h-H_h/2||_2, 2a_h, 2a_h/2), a assimetria antes da simetrização. Não é limite rigoroso do erro da Hessiana exata. Só certifica índice 1 se uma curvatura negativa, demais positivas fora do limiar e gradiente completo convergido. Modos normais são gravados em formato nativo `.modes.json`; `.hess` não é formato ORCA. As âncoras de Cholesky da R20 continuam disponíveis via `%eri pivots_file`, mas não há construção automática de âncora local para o stencil.

## 3. Superfície substituta (experimental)

`surrogate_r21.py`: GPR local de energia e gradientes, sobre os resíduos de um prior quadrático, kernel k=amplitude exp[-||q-q'||²/(2l²)]. O bloco conjunto usa cov(E,E)=k, cov(E,g')=k(q-q')/l², cov(g,E')=-k(q-q')/l² e cov(g,g')=k[I/l²-rr^T/l⁴]. Cholesky e regularização explícita, até 8 observações (640 observações escalares), propostas limitadas à região de confiança. As microetapas são propostas, sempre seguidas por avaliação verdadeira. Variância posterior não é limite certificado do erro; o modelo não é o GPR-dimer de Goswami et al. (usa coordenadas locais e não kernel de distâncias inversas). Desativado por padrão; nos testes analíticos ganho inconsistente. Não utiliza aprendizado externo ou dados de TS de referência como respostas.

## 4. Conectividade

`branch_r21.py`: ramo iniciado em ±0.06 bohr sqrt(amu) ao longo do modo negativo normalizado. Campo d(q) = -P g_m / ||P g_m|| em coordenadas ponderadas, com P projetor vibracional atualizado. Primeira etapa Euler, seguintes Adams–Bashforth de ordem 2 com passo variável: p = h[d_n + h/(2 h_prev)(d_n-d_prev)]. Com uma nova avaliação real, estima defeito e = ||p-h(d_n+d_new)/2||. Aceita apenas se energia decresce, direções têm produto positivo, deslocamento <= máximo e defeito <= max(1e-7, tol_local ||p||). Adapta h. Não é estimativa rigorosa de erro global. Em região de gradiente pequeno, otimiza o extremo com R21 e verifica mínimo, energia inferior ao TS e pequena deriva de polimento (<0.06 Å max). São dois sentidos e duas discretizações (máximo 0.18/0.04, tolerância local 0.12/0.06), preservadas da referência. `branch_heun_r21.py` mantém o integrador anterior para comparação.

A aceitação agora exige mínimos concordantes por sentido, distintos entre sentidos, discretizações não idênticas e proximidade de polilinhas amostradas: máximo simétrico das distâncias dos vértices aos segmentos da outra trajetória, em coordenadas cartesianas ponderadas na mesma orientação. Tolerância de engenharia padrão 0.02 bohr sqrt(amu). O teste não prova a trajetória exata, por isso o programa usa `nuclear_connectivity`, não `certified IRC`. O refinamento do caminho e seu erro global ainda precisam de estudo. `ADTSSEARCH` utiliza amostragem e ranking da infraestrutura anterior com refinamento R21, não a metodologia BFE completa. Certificação em índice nuclear não implica estabilidade eletrônica nem adequação físico-química do solvente.

## 5. Inputs

```
! HF STO-3G OPTTS-CONNECT
%pal
 nprocs 2
end
%maxcore 500
%resources
 budget 1200
 block 64
end
%geom
 geom_maxiter 25
 gtol 1e-5
 branch_maxiter 160
end
* xyz 0 1
N 0.000 0.000 0.010
H 1.005 0.000 0.000
H -0.5025 0.870355 0.000
H -0.5025 -0.870355 0.000
*
```

`OPT`, `OPTTS`, `FREQ`, `CONNECT` (TS inicial) e `OPTTS-CONNECT` são operações distintas. `%geom` opcional: `trust_radius 0.3`, `mode_directions 0` (automático; 1–32 explícito), `surrogate true` (experimental para selas), `branch_integrator ab2|heun`, `path_agreement_tol 0.02`. Os parâmetros anteriores do SCF, DFT, solvente, ERI e recursos continuam válidos. Em `ADTSSEARCH`, as opções do refinamento local são utilizadas; amostragem de caminhos e controle de cobertura ainda não constituem BFE. A regra de seleção de duas discretizações de ramo continua fixa nesta revisão. `hess_step` em unidades ponderadas na certificação, `gtol` Eh/bohr cartesiano. `budget` limita avaliações novas, inclusive Hessianas e ramos. Um stencil interrompido não certifica o candidato.

## 6. Relatório e organização

`report_r21.py`: largura-alvo 100 caracteres (98 medidos), cabeçalho centralizado ASCII, seções alinhadas, SCF em tabela, componentes de gradiente, classificação, histórico da otimização, resumo de conectividade e tempo acumulado em h/min/s e horas decimais no final. Sem relógio lateral por evento. Tempos de fase podem sobrepor-se e não são aditivos. O log de eventos retém `elapsed_s` preciso; arrays extensos permanecem nos dados estruturados, não são truncados no arquivo de evidência. O tempo reportado é o da sessão até a finalização científica; não inclui a escrita final do manifesto.

- `<job>.out`, `.summary.json`, `.final.xyz`, `.grad`, `.freq`, `.hess`, `.modes.json` (quando aplicável); `.energies.csv`, `.trj.xyz` continuam como histórico de avaliações, não caminhos mínimos.
- `<job>.results/evaluations/scf.jsonl` e `engrad.jsonl`: geometria, identidade, energia, metadados eletrônicos, gradiente e contribuições disponíveis. Dois arquivos de evidência em vez de dois arquivos por geometria; os checkpoints individuais ainda existem em `.adts_work/`.
- `<job>.results/molecular/<session>/OPT_####/`: initial.json, candidate.xyz/json (antes da certificação), accepted.trj.xyz, rejected.trj.xyz quando aplicável, steps.csv/jsonl, optimizer.json e final.xyz se concluído. Cada otimização independente tem diretório próprio; os arquivos não são IRC.
- `<job>.results/connectivity/BRANCH_##/`: profile.csv com referência TS, comprimento acumulado em bohr sqrt(amu), E e energia relativa, downhill.trj.xyz, endpoint.xyz e propriedades/qualificação do extremo. `agreement.json` traz o teste de concordância e `summary.json` as barreiras eletrônicas. Os caminhos do grafo de ADTSSEARCH mantêm diretórios de candidatos, amostragem e mecanismos; seus perfis não são trajetórias IRC concatenadas.
- `<job>.results/timing.json`: segundos/horas, tempos de fases, tempos por avaliação completa, contagem de eventos. `manifest.json` com SHA-256 dos arquivos fechados. `.logs/events.jsonl` retém todos os eventos emitidos, inclusive metadados longos e tempo em segundos. `.adts_work/` guarda checkpoints e identidade do protocolo; retomada reproduz otimização a partir de cache, não retoma estado interno de um otimizador interrompido. Checkpoints de versões diferentes são incompatíveis.

## 7. Evidências

Todos os resultados são testes de desenvolvimento. H2 HF/STO-3G: 12 E/g, E=-1.1175058851573252 Eh, ||g||=1.36148e-8, frequência 5481.265 cm^-1. Limite de uma iteração: 2 E/g, inconclusivo, Hessiana não solicitada. NH3 HF/STO-3G: R20 OPTTS 63 E/g, R21 39 E/g, E=-55.43766531021238 Eh, ||g||=1.202697e-6, modo imaginário -1081.376828 cm^-1, demais cinco reais. Diferença energética ~1.5e-12 Eh. A comparação não constitui medida controlada de tempo.

NH3 OPTTS-CONNECT (mesma entrada): referência Heun 729 E/g, AB2 515 E/g; quatro mínimos recuperados (dois pares de discretização), barreira eletrônica ~11.1411 kcal/mol, discrepâncias de polilinha 0.00227998 e 0.00228681 bohr sqrt(amu). CONNECT separado a partir da mesma geometria TS arquivada: Heun 716, AB2 502 E/g, ambos com 2 discretizações. As trajetórias são downhill, não IRC certificado. Integração ainda cara. 515 SCF e 515 ENGRAD registrados no JSONL; 73 arquivos no manifesto de resultados, hashes conferidos; 5 otimizações separadas. A contagem inclui todas as avaliações para certificação e os ramos.

Superfícies analíticas: poço duplo, duas selas de Müller–Brown e quadrática rotacionada de 24 dimensões; GPR e não GPR encontram as selas de partidas locais, sem aceleração uniforme. No caso distante de Müller–Brown, o R21 chega à outra sela, não à referência inicialmente pretendida. Quadrática 24D: 44 E/g de busca, 96 de certificação, total 140 contra 146 da referência. Rede diatômica analítica: dois mínimos, uma sela, barreira 0.0625 Eh, 122 avaliações, concordância das polilinhas ~1.95e-5. Caso de extremos duplicados rejeitado. Regressão de relatório com manifesto e largura <=100.

## 8. Limites e próximas intervenções

Pendente: coordenadas internas redundantes e recartografia/transferência da curvatura em mudanças grandes; escolha de modos robusta para sistemas de alta dimensão, busca partindo de regiões convexas e sela distante; GPR com descritores invariantes e benchmarks mais amplos; qualificação da continuidade local de Cholesky e do erro de quadratura/solvatação para Hessianas; redução do custo de certificação completa mantendo critérios independentes; comparação de IRC com referência e caminhos bifurcados; perfis reacionais completos de silicatos com PBE0/6-31+G(d,p)-6d em água e benchmarks NPAD. Nenhum ganho nos núcleos quânticos é reivindicado nesta revisão. A qualificação física do solvente permanece parcial. O modelo BFE de múltiplas frentes é etapa 6, não implementado integralmente aqui.

## Referências

- Goswami et al., Efficient Implementation of Gaussian Process Regression Accelerated Saddle Point Searches with Application to Molecular Reactions, arXiv:2505.12519. https://arxiv.org/abs/2505.12519 (inspiração para memória local de E/g, não reprodução do algoritmo).
- D'Arcangelo et al., Leveraging analog quantum computing with neutral atoms for solvent configuration prediction in drug discovery, Phys. Rev. Research 6, 043020 (2024). DOI 10.1103/PhysRevResearch.6.043020. Trata de solvatação/posicionamento de água, não de otimização de selas; não fundamenta o integrador R21.

## 9. Qualificação Standalone
Instalação cumulativa sobre R14 íntegra verificada. `--version`, `mathtest` e `networktest` concluídos no runtime privado. A execução molecular Standalone H2_OPT foi interrompida pelo limite de execução do ambiente durante a compilação inicial; não constitui aprovação molecular Standalone. Os cálculos moleculares completos aqui reportados foram executados pelo código-fonte. A qualificação no NPAD permanece pendente.
