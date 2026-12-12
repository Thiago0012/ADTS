# ADTS v0.22 — instruções R10
Extraia o ZIP do motor. O diretório `R10` é a nova camada de busca; os módulos anteriores continuam no mesmo nível. Dependências em `requirements.txt` na raiz. Linux, ambiente Python compatível (a série foi testada em Python 3.13). Não precisa de ORCA, Gaussian ou xTB.

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
cd R10
python test_pes_r10.py
python test_network_r10.py
python test_nh3_r10.py
python test_nh3_connect_r10.py
# preserve o resultado inicial, necessário à repetição mais estrita
cp nh3_connect.json nh3_connect_first.json
python test_nh3_connect_tight_r10.py
```
Os testes podem sobrescrever os resultados no diretório de trabalho: faça cópia dos arquivos arquivados antes de executar. Para a malha retrospectiva, `python archived_mesh_r10.py --data-dir /caminho/dos/zips` requer os três ZIPs originais privados. Para as duas novas energias do silicato, `python real_mesh_r10.py` usa as geometrias R9 já incluídas. Tempo e memória dependem do hardware.

### Busca geral experimental
```bash
python search_r10.py H2_pair.inp H2_R.xyz H2_P.xyz --fixed-atom-order --out meu_teste --mesh 5 --candidates 1
```
O exemplo H2 é controle negativo (os extremos relaxam ao mesmo mínimo); saída 2 sem aresta é esperada. Para seu sistema, use input nativo SP packed HF/PBE/PBE0 sem D2 e XYZ com a mesma composição e ordem atômica. Dois ou mais XYZ como argumentos posicionais; geometrias opcionais de memória com `--memory arquivo1.xyz arquivo2.xyz`. `--mesh`, `--candidates`, `--maxiter` e `--max-pairs` ajustam esforço; `--unrelaxed` e `--no-connect` são diagnósticos, não certificação. `--resume` reaproveita avaliações se o protocolo e arquivos forem idênticos. O diretório precisa estar vazio na primeira execução. Saídas `search.json`, `job.json`, `evaluations.out`, `checkpoint/`, XYZ dos candidatos. Para ver estados incompletos consulte `failure.json` se existir. A busca verifica conectividade nuclear, não substitui auditoria de estabilidade eletrônica nem garante encontrar todos os caminhos. Use scripts nativos R7/R9 para SP/ENGRAD existentes. Não foi testada integralmente no NPAD.
