# ADTS v0.21 — revisão R9 experimental

## Instalação
Python 3.13 no ambiente dos ensaios; dependências NumPy 2.3.5, SciPy 1.17.0, Numba 0.65.1, threadpoolctl 3.5–3.x. Use ambiente virtual separado. Não exige ORCA, Gaussian, xTB ou conectividade externa para calcular. O pacote mantém R7 e R6/R5 para as operações anteriores.

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=4
cd R9
python native_r9.py H2_native.inp --out teste_h2
```

`native_r9.py` aceita input nativo R7 com tarefa `SP` ou `ENGRAD` para HF, PBE e PBE0, backend packed, sem D2. `ENGRAD` s/p/d; solvente eletrostático próprio, não SMD. Outras operações anteriores estão em `../R7_base/adts.py`. Não alterar tolerâncias para fazer o cálculo caber. O experimento de aceleração s/p não é habilitado no núcleo entregue.

## Busca de dois extremos
Use um .inp de protocolo com tarefa SP (por exemplo NH3.inp). Os arquivos XYZ devem conter exatamente a mesma composição e ordem de átomos, em Å. `--fixed-atom-order` declara responsabilidade explícita pelo mapeamento. O programa otimiza os extremos na PES selecionada, certifica mínimos nucleares, gera candidatos geométricos sem consultar TS de referência, refina e tenta recuperar os dois ramos.

```bash
python search_r9.py NH3.inp NH3_R.xyz NH3_P.xyz \
  --fixed-atom-order --images 5 --candidates 3 --out minha_busca
```

Para muitos mínimos, forneça mais XYZ posicionais; por padrão investiga todos os pares. Para geometrias auxiliares (inclusive de tentativas antigas), use `--memory tentativa1.xyz tentativa2.xyz`; elas serão sementes, não mínimos presumidos e não energias reusadas. Arquivos multiframe e logs não são lidos diretamente nesta interface; os leitores históricos do projeto continuam disponíveis. Não misturar carga, composição, protocolo ou ordem de átomos. Para uma nova busca, use novo diretório.

`--resume` reaproveita avaliações E/g verificadas pela identidade do protocolo, hash dos códigos e coordenadas. O fluxo reinicia a lógica da busca com cache; não é retomada completa de estado do otimizador. Se uma interrupção externa deixar RUN.lock, confirme antes que não existe processo ativo; só então remova esse lock. Não reutilizar checkpoints de versões diferentes. O orçamento de novas avaliações é configurado em `%resources budget`. Não há garantia de descoberta exaustiva nem de tempo de execução.

```bash
python export_network_r9.py minha_busca/search.json minha_rede
```

Saídas: `search.json`, `evaluations.out`, `checkpoint/`, geometrias de extremos e candidatos; exportador gera `edges.tsv`, `summary.out`, `network.json`, geometrias de mínimos/selas aceitas e trajetórias numéricas dos ramos. O grafo é nuclear, não uma certificação de estado eletrônico ou de IRC exato. A classificação das barreiras usa energia eletrônica e apenas caminhos simples recuperados. Caminhos de maior barreira são os maiores da amostra, não um máximo global. As Hessianas e frequências são em espaço vibracional ponderado pela massa; a classificação usa dois passos de FD e testa gradiente cartesiano completo.

## Testes
- `python test_graph_r9.py` — rede sintética e dimensão vibracional.
- `python native_r9.py H2_native.inp --out novo_h2` — input real integrado, teste curto.
- `python test_gradient_r9.py` — comparação direcional com FD, leva mais tempo; requer PYTHONPATH ou importar bootstrap no início. O registro `validated_core_original.json` guarda a primeira execução completa; houve tentativas posteriores interrompidas durante compilação.
- `python test_workflow_r9.py` — teste molecular NH3 com HF histórico exato, usando só os extremos; reproduzir em diretório novo e com orçamento disponível. O teste não é uma demonstração de busca completa no motor compacto.
- `python real_diagnostic_r9.py` — diagnóstico retrospectivo local da geometria candidata INT04, usando o motor R5/R6/R7 validado para energia, não a nova derivada compacta. O usuário deve ter autorização para os dados privados contidos no pacote.
- `python real_r9.py INT1` — tentativa de gradiente compacto do silicato, não concluída no ambiente original; pode ser retomada como novo cálculo local.

R9 não aprovada para produção nem equivalente a ORCA/Gaussian. A integração das derivadas compactas ainda requer verificação completa de gradientes, estabilidade orbital e malha para moléculas grandes. As bases difusas/polarizadas dos dianions e os TS independentes INT03/INT04 permanecem pendentes. O uso do NPAD deve seguir as regras reais de conta, partição e recursos; não foi testado lá.
