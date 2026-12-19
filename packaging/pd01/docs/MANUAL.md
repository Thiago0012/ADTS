# Uso operacional • PD01

Após a [instalação](INSTALL.md), crie uma pasta de cálculo fora da árvore instalada e copie os exemplos desejados. Todos os caminhos abaixo partem de uma pasta nova.

    cp "$ADTS_HOME"/examples/* .
    adts h2.inp > h2.out
    adts opt.inp > opt.out
    adts PBE.inp > PBE.out
    adts PBE0.inp > PBE0.out
    adts sc01.inp > sc01.out
    adts sc02.inp > sc02.out
    adts nh3.inp --level restart --out ts > nh3.out
    adts freq.inp --from-ts ts/ts.json > freq.out
    adts irc.inp --from-ts ts/ts.json > irc.out
    adts nh3.inp --advanced ADV.json > advanced.out
    adts nh3.inp --advanced MR.json > refined.out

Redirecione stderr separadamente ou com 2>&1. O shell pode truncar um .out existente antes de iniciar o ADTS. Escolha nomes distintos, ou use set -C no Bash. A pasta de resultados padrão é <nome>.adts com sufixo exclusivo em colisões. --out escolhe uma pasta **nova**, nunca o arquivo de texto. --plan verifica a entrada e a estimativa nativa sem uma avaliação eletrônica. --help lista as opções do lançador. Não há serviço online, conta, Git ou motor eletrônico externo em tempo de execução.

## Tarefas e limites

* ENGRAD retorna energia em Eh e gradientes em Eh/bohr. Coordenadas cartesianas do input em Å, geometrias internas em bohr. Use os exemplos como contrato de sintaxe. Não remova carga e multiplicidade. Preserve a ordem atômica e a convenção de base nativa.
* OPT usa o despachante de mínimos run_r314 da própria revisão. Conserva os controles nativos desse caminho, sem forçar EVD, SC02 ou TightSCF onde não eram oferecidos. Não combine OPT com tarefas de sela. ENGRAD, OPTTS, FREQ e IRC usam o fluxo integrado R315 e EVD por padrão. --optimizer AB ativa a recuperação Q02.1. O padrão sem manifesto segue a seleção upstream. As variantes Advanced e refined são experimentais, com controle de orçamento e mapa atômico no JSON.
* OptTS Freq IRC na mesma linha de tarefa ativa a cadeia integrada nativa. A validação desta edição mediu também a interface separada com --from-ts. O pacote ts.json transporta coordenadas verificadas. Frequências e conectividade exigem nova certificação. Índice um, conexão e identidade química são afirmações distintas. O IRC avalia concordância numérica empírica. O exemplo FREQ utiliza a geometria do pacote TS. Os outputs incluem, quando aplicáveis, H_mw.txt (Hessiana projetada em Eh/(bohr² u)), freq_cm-1.txt (negativo indica modo imaginário), stationary_check.xyz, trajetórias IRC e result.json com modos, projeções e histórico.
* SC01 usa ADTS-SOLV(Water-GC2) no domínio nativo. SC02-G experimental usa ADTS-SOLV(Water-SC02) em HF/STO-3G, TightSCF, solução densa e restrições do planejador. O exemplo aquoso é uma verificação operacional em H₂O a 350 pontos. Nenhum fallback automático de solvente. A classificação científica dos silicatos permanece aberta.
* O .out reúne input, estado, resultados, métricas e localização dos artefatos. Não confunda a última avaliação de um estêncil com a geometria estacionária. Standard reduz a duplicação de eventos e remove a área nativa de trabalho privada em êxito de uma entrada simples. Múltiplas sementes conservam seus subdiretórios. Restart retém native, órbitas e checkpoints. Debug preserva também os registros detalhados, relatório bruto e scratch. Diretórios em execução são privados do ADTS. Não coloque dados próprios dentro deles.
* Código 0 indica sucesso do contrato da tarefa. Falhas, sinal, recusa científica ou orçamento esgotado retornam código diferente de zero. Confira status, certificado e conectividade no JSON. Em falha ou sinal a pasta native fica disponível até o ponto que foi gravado. SIGKILL e falha do nó só preservam o que já foi persistido. Para retomar use a mesma instalação, parâmetros, input e opções.

    adts nh3.inp --level restart --resume-from ts --out retomada > retomada.out
    adts nh3.inp --resume-from ts --replay-only --out replay > replay.out

O replay recusa uma avaliação ausente. A retomada reaproveita registros completos compatíveis e reexecuta o otimizador. Não é restauração de processo. OPT aceita uma única origem de retomada com mesmo nome e identidade da entrada, sem --replay-only. Standard concluído não é fonte de retomada. O protocolo inclui a árvore do motor. Não reutilize checkpoints entre o checkout científico original e esta distribuição enxuta. Não edite identificadores ou tolerâncias para forçar reutilização.

## HPC

Processo único, sem MPI. Harmonize %pal nprocs com --cpus-per-task e a afinidade real. O limite de %maxcore é por thread, em MiB. Reserve memória adicional para interpretador, compilação, bibliotecas e arquivos mapeados. O planejador pode recusar um trabalho. Pico de RSS não é uma garantia sobre a memória futura. --scratch tem precedência sobre ADTS_SCRATCH, SLURM_TMPDIR e TMPDIR. Os fatores temporários ficam no scratch, checkpoints na pasta de resultados persistente. Aponte ADTS_CACHE para uma pasta privada, gravável e de confiança, por padrão ~/.cache/adts ou XDG_CACHE_HOME/adts. O primeiro uso pode compilar kernels. Para nós heterogêneos, use cache separado por arquitetura.

    export ADTS_HOME="$HOME/.local/opt/adts-31.5.3.1"
    sbatch --partition=intel-128 --cpus-per-task=1 --mem=3G "$ADTS_HOME/slurm/npad.sbatch" nh3.inp --advanced MR.json

Personalize conta, tempo, módulos e partição conforme disponibilidade do NPAD/UFRN. O script usa exec, USR1 antes do limite, stdout e stderr por job, nível Restart e identificador de reenvio. Testes locais não substituem submissão real ao escalonador.
