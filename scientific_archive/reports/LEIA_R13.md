# ADTS v0.25 — R13 | execução nativa e validação de regressão

Motor eletrônico próprio, sem dependência do executável ORCA. A interface é inspirada no ORCA, não é um clone nem um parser universal de inputs ORCA. Preserve a versão anterior para reprodutibilidade; checkpoints de uma versão não são compatíveis com mudanças de código. Não utilize uma pasta de cálculo existente para iniciar uma versão nova.

## Instalar no Ubuntu

Extraia `ADTS_Motor_Integrado_v0.25.zip` em `~/programas_quimica`. Python 3.12/3.13 e as versões de `requirements.txt` são necessárias. Para instalar em ambiente novo (requer acesso à rede):

```bash
cd ~/programas_quimica/ADTS_Motor_Integrado_v0.25
bash instalar.sh
./adts --version
```

Se a v0.24 já tem um ambiente com as versões corretas, não é necessário instalar outra vez:

```bash
bash instalar.sh --use-existing "$HOME/programas_quimica/ADTS_Motor_Integrado_v0.24/.venv/bin/python"
```

O instalador registra o executável Python em `.adts-python` e não substitui um link `~/.local/bin/adts` de versão anterior. Use sempre o caminho absoluto da versão desejada, ou `./adts` na pasta de instalação. O arquivo de configuração é criado localmente, não distribuído. Teste offline de ambiente existente efetuado com Python 3.13.5. Instalação limpa com download de pacotes e teste no Ubuntu 24.04/NPAD do usuário permanecem não verificados.

## Teste rápido e Rota C

```bash
ADTS="$HOME/programas_quimica/ADTS_Motor_Integrado_v0.25/adts"
mkdir -p ~/calculos_ADTS/H2_v025
cp ~/programas_quimica/ADTS_Motor_Integrado_v0.25/examples/H2/H2.inp ~/calculos_ADTS/H2_v025/
cd ~/calculos_ADTS/H2_v025
"$ADTS" H2.inp
```

Para a Rota C, copie `examples/Rota_C` inteira para uma pasta nova, fora da instalação; a pasta separada também é distribuída. Não alterar RC/PC e não copiar TS conhecido para teste cego.

```bash
mkdir -p ~/calculos_ADTS
cp -r ~/programas_quimica/ADTS_Motor_Integrado_v0.25/examples/Rota_C ~/calculos_ADTS/Rota_C_v025
cd ~/calculos_ADTS/Rota_C_v025
"$ADTS" Rota_C.inp --plan
"$ADTS" Rota_C.inp
```

Em um segundo terminal na pasta do cálculo: `tail -f Rota_C.out`. O ADTS escreve o `.out` diretamente; NÃO use `> Rota_C.out`. Retomada, se interrompido: `"$ADTS" Rota_C.inp --resume` (mesma entrada, geometria, código e dependências). O mecanismo reaproveita avaliações E/g completas; não restaura o estado de SCF/otimizador. O SCF isolado sem gradiente é preservado, mas será recalculado para obter o gradiente. `Rota_C.srm` é modelo Slurm não testado no NPAD. O arquivo de entrada da Rota C mantém PBE0/6-31+G(d,p)-6d e solvatação ADTS (não SMD). A disponibilidade real de RAM/disco limita a execução; não reduza tolerâncias para mascarar falhas.

## Arquivos finais

- `.inp`, arquivos `.xyz` referenciados: entrada, nunca sobrescrita pelo driver em condições normais de execução.
- `.out`: relatório humano contínuo, recursos, SCF, gradientes, etapas, classificação, energia final quando disponível, tempo, RSS e estado de convergência.
- `.final.xyz`: estrutura da operação de geometria única; não é gerada para rede multiestrutural.
- `.grad`, `.freq`, `.hess`: gradiente cartesiano, frequências e Hessiana vibracional projetada quando calculados. `.hess` não segue o formato ORCA. Frequências negativas indicam modos imaginários.
- `.trj.xyz`, `.opt.trj.xyz`, `.opt`, `.energies.csv`: avaliação eletrônica e ciclos de otimização. A trajetória de avaliações contém deslocamentos e tentativas rejeitadas; não é IRC nem MEP. A trajetória de otimização contém ciclos registrados, não toda a trajetória de reação.
- `.network.json`, `.edges.tsv`, `.paths.csv`, `<prefixo>_caminhos/`: candidatos, mínimos, selas, trajetórias e conectividade nuclear amostrada em buscas múltiplas; ranking eletrônico, não cinético. Não há garantia de completude global.
- `.json`: resumo estruturado do cálculo; `.last_scf.xyz`, `.last_gradient.xyz`, `.last.grad`: evidências parciais quando aplicável. `.adts_work/`: arquivos internos, checkpoint, identidade e scratch, ocultos; não apagar durante execução.

## Estados de encerramento

`ADTS TERMINATED NORMALLY` e código 0 representam a conclusão da operação solicitada conforme os critérios internos; não equivalem a certificação eletrônica ou química absoluta. `FREQ` pode ser calculada em geometria não estacionária e recebe indicação explícita. `OPTTS` exige sela de índice 1, não mínimo. `ADTSSEARCH` exige ao menos uma conexão confirmada para cada par solicitado, não apenas alguma aresta. `ADTS ENDED WITHOUT REQUESTED CONVERGENCE` e código 2 identificam falha ou resultado inconclusivo. Se houver encerramento abrupto sem marcador final, examine os checkpoints e o último evento.

## Validação e limitações

Consulte `R12/validation_r13/` e `RELATORIO_R13.md`. A matemática eletrônica, Cholesky bloqueada e algoritmos de busca da R12 foram mantidos; R13 altera a interface, validação e semântica de conclusão. A Rota C foi planejada e testada com insuficiência de memória induzida; não foi executada integralmente. O modelo não é equivalente a ωB97X-D3/SMD do ORCA e ainda não foi validado em comparação direta de energias/gradientes na Rota C. A análise de sela NH3 começa próxima à transição; não valida descoberta cega de todas as rotas nem conectividade IRC. A proteção de arquivos não é uma fronteira de segurança contra modificações concorrentes maliciosas do filesystem. A versão é uma candidata de pesquisa testada, não um produto certificado de funcionamento universal.
