# ADTS 0.26 (R14) — Standalone Linux x86-64

**Research preview · distribuição autônoma, build 1.** Este pacote contém o motor ADTS R14, um interpretador privado, o carregador dinâmico Linux, bibliotecas nativas e numéricas, exemplos, scripts Slurm, documentação e resultados de testes. Não requer instalar Python, pip, NumPy, SciPy, Numba, LLVM, um ambiente virtual, módulos do cluster ou privilégios administrativos. O motor continua utilizando Python internamente e compilação JIT; não foi convertido para Fortran/C++ nesta revisão.

## 1. Instalação offline

Baixe `ADTS-0.26-R14-linux-x86_64.tar.gz` e o arquivo `ADTS-0.26-R14-linux-x86_64.tar.gz.sha256`. Use o diretório que contém ambos. Verifique a transferência:

```bash
sha256sum -c ADTS-0.26-R14-linux-x86_64.tar.gz.sha256
```

Confira o espaço e a cota. A distribuição ocupa cerca de 0,4 GiB após extração, além do arquivo compactado. Os cálculos da Rota C precisam de muitos GiB adicionais; esse requisito não está incluído na instalação.

```bash
mkdir -p "$HOME/programas_quimica"
tar -xzf ADTS-0.26-R14-linux-x86_64.tar.gz -C "$HOME/programas_quimica"
export ADTS_HOME="$HOME/programas_quimica/ADTS-0.26-R14-linux-x86_64"
bash "$ADTS_HOME/instalar.sh"
"$ADTS_HOME/adts" --version
```

A saída esperada é `ADTS 0.26 (R14)`. `instalar.sh` verifica o manifesto SHA-256 e o executável, sem fazer downloads. Opcionalmente `bash "$ADTS_HOME/instalar.sh" --link` cria o comando versionado `~/.local/bin/adts-0.26`, sem sobrescrever outro programa. A extração é suficiente: não há dependências a instalar. Use sempre o executável `adts` **na raiz** desta distribuição, e não `engine/adts` ou `engine/instalar.sh` (arquivos históricos mantidos para rastreabilidade científica).

O pacote é relocável, não contém caminhos de instalação fixos no launcher e não modifica o `.bashrc`, outras versões ou a instalação do sistema. Não execute diretamente o binário interno `runtime/bin/python3.13`; o launcher usa o carregador e bibliotecas privados. Não instale em um sistema de arquivos `noexec`. O launcher requer Linux x86_64 e comandos Unix básicos (Bash, uname, readlink, dirname; para verificação, sha256sum). Não suporta ARM, Windows nativo ou macOS. Caminhos com espaços foram testados; caminhos com `:` ou quebra de linha são rejeitados.

### Notebook — teste funcional

```bash
"$ADTS_HOME/adts" doctor
"$ADTS_HOME/adts" selftest --gradient
```

O teste verifica as versões, a origem privada das bibliotecas carregadas, JIT paralelo OpenMP, álgebra linear e energia/gradiente HF/STO-3G do H2. Resultado esperado: `PASS` e energia -1.116759307506 Eh. Use `selftest` sem a opção para apenas SP. A primeira compilação JIT tem custo. Execute o teste quando houver memória e CPUs disponíveis; não é necessário interromper o cálculo antigo.

## 2. Utilização

Crie um diretório de cálculo novo (não escreva resultados na instalação):

```bash
mkdir -p "$HOME/calculos_ADTS/Rota_C_v026"
cp "$ADTS_HOME/examples/Rota_C/"{Rota_C.inp,RC.xyz,PC.xyz} "$HOME/calculos_ADTS/Rota_C_v026/"
cd "$HOME/calculos_ADTS/Rota_C_v026"
"$ADTS_HOME/adts" Rota_C.inp --plan
"$ADTS_HOME/adts" Rota_C.inp
```

O exemplo usa 4 threads e 700 MiB por thread. O programa cria o próprio `Rota_C.out`, além de resultados estruturados e arquivos por mecanismo. Não redirecione stdout para o `.out`. `tail -f Rota_C.out` acompanha o relatório; `tail -f Rota_C.logs/events.jsonl` acompanha os eventos técnicos. Para retomar a mesma execução sem alterar input, geometria, versão ou dependências: `"$ADTS_HOME/adts" Rota_C.inp --resume`. A retomada reutiliza avaliações completas; não restaura uma iteração parcial de SCF ou gradiente. Não reutilize checkpoints da v0.25.

## 3. NPAD — instalação e validação

Use o mesmo arquivo compactado do notebook. Transfira para sua conta autorizada pelo mecanismo habitual SSH/SCP/SFTP. O portal institucional é https://npad.ufrn.br/ . O tutorial acadêmico https://heltonmaia.com/deeplearning/chapters/ch8/ch8.html apresenta `sc2.npad.ufrn.br`, porta 4422; confirme com o seu acesso habitual. Exemplo **a partir do notebook**, substituindo SEU_LOGIN pelo login real:

```bash
scp -P 4422 ADTS-0.26-R14-linux-x86_64.tar.gz ADTS-0.26-R14-linux-x86_64.tar.gz.sha256 [redacted]:~/
ssh -p 4422 [redacted]
```

No NPAD, faça somente instalação/verificação leve no nó de login; não execute cálculos pesados nele. Antes de extrair, confira cota e arquitetura (`quota -s`, `df -h "$HOME"`, `uname -m`). Repita os comandos da seção 1 no diretório onde salvou os arquivos. Se a cota do HOME não for suficiente, use outro diretório autorizado, atualizando ADTS_HOME. **Não** copie o ambiente virtual do notebook nem carregue Python do NPAD. Não execute com `sudo`.

### 3.1. Validação curta no nó de computação

```bash
export ADTS_HOME="$HOME/programas_quimica/ADTS-0.26-R14-linux-x86_64"
sinfo -o '%P %c %m %l %a'
mkdir -p "$HOME/calculos_ADTS/validacao_v026"
cd "$HOME/calculos_ADTS/validacao_v026"
sbatch --test-only "$ADTS_HOME/npad/validate.slurm"
sbatch "$ADTS_HOME/npad/validate.slurm"
squeue -u "$USER"
```

Se a versão local de Slurm não aceitar `--test-only`, consulte a política do cluster e use `sbatch` após revisar o script. Se a partição `intel-128` não estiver disponível, use `sbatch --partition=PARTICAO_AUTORIZADA ...` com uma partição realmente disponível. O script solicita uma tarefa multithread, 2 CPUs, 4 GiB e 30 min. O teste deverá terminar com `PASS`, sem necessidade de internet. Leia `slurm-ID.out` (substitua ID pelo identificador real). Esta etapa é necessária: o pacote foi testado no ambiente de desenvolvimento, não nos nós do NPAD.

### 3.2. Benchmark ENGRAD da Rota C (32 threads)

Após a validação curta, escolha a área de trabalho/scratch **autorizada e compartilhada** que tenha espaço e que esteja disponível aos nós. O tutorial citado descreve `/scratch/global/SEU_LOGIN`; confirme na sua conta e não assuma que a variável está definida. Exemplo usando `SCRATCH_GLOBAL` se estiver configurada:

```bash
printf '%s\n' "${SCRATCH_GLOBAL:-NAO_DEFINIDO}"
# Apenas se a variável mostrar o diretório autorizado real:
WORK="$SCRATCH_GLOBAL/calculos_ADTS"
mkdir -p "$WORK"
cp -a "$ADTS_HOME/npad/benchmark" "$WORK/benchmark_v026"
mkdir -p "$WORK/temporarios"
export ADTS_SCRATCH="$WORK/temporarios"
cd "$WORK/benchmark_v026/t32"
sbatch --test-only ../benchmark.slurm
sbatch ../benchmark.slurm
squeue -u "$USER"
```

O input solicita 32 threads, 96.000 MiB de orçamento interno e o mesmo modelo químico (PBE0/6-31+G(d,p)-6d, ADTS água). O script solicita 112 GiB ao Slurm. **O motor limita o orçamento efetivo a 80% da memória disponível**, portanto 112 GiB de alocação podem limitar o orçamento efetivo a aproximadamente 89,6 GiB ou menos. Se a política, hardware e cotas permitirem, `sbatch --mem=120G ../benchmark.slurm` dá margem suficiente para o orçamento nominal de 93,75 GiB, sujeito a disponibilidade. Não force recursos superiores à cota. Os scripts não utilizam MPI e não solicitam 32 tarefas independentes. Ajuste a partição, o tempo e memória à sua alocação real. Os scripts foram verificados por sintaxe, não submetidos a um Slurm real. O preflight mede afinidade, memória e escrita em scratch no nó. Não há ganho de velocidade presumido: compare os tempos reais da avaliação completa com os 11164,70 s da v0.25 no notebook.

`benchmark/t4`, `t8`, `t16`, `t32` têm a mesma geometria e modelo, com diferentes números de threads. Para outros casos, entre no diretório correspondente e use `sbatch --cpus-per-task=N ../benchmark.slurm` com N igual ao `nprocs` do input. O script rejeita divergência. Não execute todos os benchmarks simultaneamente sem autorização.

### 3.3. Busca completa, somente após benchmark

```bash
cp -a "$ADTS_HOME/npad/Rota_C_32" "$WORK/Rota_C_32_v026"
cd "$WORK/Rota_C_32_v026"
sbatch --test-only Rota_C.slurm
sbatch Rota_C.slurm
```

A busca completa pode exceder o limite de tempo. Em uma nova alocação, a retomada é `ADTS_RESUME=1 sbatch Rota_C.slurm` mantendo o input e o ambiente idênticos. Arquivos incompletos e temporários podem permanecer após encerramento abrupto. Não remova scratch de um job ativo. A política do NPAD prevalece sobre este modelo de script.

## 4. Conteúdo, evidência e limites

- `adts`, `instalar.sh`, `selftest.py`, `BUILD_INFO.txt`: distribuição autônoma.
- `runtime/`: CPython 3.13.5, NumPy 2.3.5, SciPy 1.17.0, Numba 0.65.1, llvmlite 0.47.0, threadpoolctl 3.6.0; carregador Linux e bibliotecas privadas; Numba OpenMP obrigatório nesta build. A glibc do sistema não é usada pelo processo científico nos testes locais. O kernel e CPU do host são usados. O binário Python privado deriva de Debian; não é um runtime compilado em uma baseline manylinux antiga.
- `engine/`: árvore R14 e histórico preservados; manifesto original `MANIFESTO_R14_SHA256.txt` conferido integralmente. Consulte `docs/VALIDACAO_CIENTIFICA_R14.md` e `engine/R14_validation/` para testes da versão fonte. A compilação JIT e as equações do motor são mantidas.
- `release_tests/`: testes realmente executados com esta distribuição privada, diagnóstico e plano Rota C. O planejamento não é execução com 32 threads. A distribuição foi testada em Linux x86_64/glibc 2.41 no ambiente de desenvolvimento; ainda não em Ubuntu 24.04 físico ou nós do NPAD. Compatibilidade com kernel/CPU/SELinux/montagens/políticas antigas não é garantida. O runtime privado evita depender da versão do Python ou glibc do host nos caminhos testados; não é um contêiner, sandbox de segurança ou garantia de compatibilidade universal. Se aparecer `Illegal instruction`, `GLIBC`, `Permission denied` ou falha JIT, registre o erro e não tente contornar as restrições institucionais.
- `examples/`, `npad/`: exemplos copiáveis e scripts de submissão.
- `SHA256SUMS`: integridade dos arquivos do pacote; checksum não equivale a assinatura digital de uma empresa. `docs/native-dependencies.json` e `docs/licenses/`: procedência e licenças de terceiros. Para distribuição pública/comercial posterior é necessária auditoria formal de licenças e obtenção/fornecimento dos fontes correspondentes quando exigidos, além de build reproduzível em baseline Linux antiga, CI multissistema, testes prolongados e assinatura do release. Esta é uma distribuição privada para pesquisa, não certificação industrial.

**Limites científicos:** Rota C ainda não concluída; não foi demonstrada equivalência com ORCA, exatidão independente de toda a PES nem eficiência em 32 threads. ADTS água não é SMD. O novo empacotamento não altera as equações, tolerâncias ou método, e não garante aceleração dos cálculos. Cholesky e outras estruturas continuam disk-backed; as melhorias algorítmicas permanecem em aberto. Para validação de mecanismos, distingua gradiente completo, otimização geométrica, classificação de sela e conectividade nuclear.
