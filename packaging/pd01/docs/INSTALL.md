# ADTS 31.5.3.1 • Professional Distribution PD01

Pré-lançamento experimental de engenharia para Linux x86_64. O motor eletrônico é o do ADTS. Nenhuma licença de outro programa de química é necessária. Esta edição não constitui qualificação geral de mecanismos, solventes ou sistemas de grande porte.

## Instalar sem privilégios

Use um interpretador CPython **3.12** completo (incluindo módulos padrão ssl, ctypes, bz2 e lzma), glibc ≥2.28, libstdc++, libgcc, libgomp, Bash, coreutils, espaço livre de pelo menos 1,5 GiB para a instalação e espaço adicional para os cálculos. No Ubuntu 24.04 o executável esperado é python3.12. Em cluster, carregue o módulo local correspondente ou exporte ADTS_PYTHON com o caminho do interpretador. Não é necessário pip ou venv no sistema. A instalação não altera o shell nem o Python do usuário.

Baixe o .tar.gz da aplicação **ou** o .zip, o arquivo ADTS-deps-cp312-Linux-x86_64.tar.gz e SHA256SUMS da mesma pré-release. Use um diretório vazio. Valide também a origem do manifesto. Os hashes verificam integridade e não são uma assinatura digital.

    sha256sum --check --ignore-missing SHA256SUMS
    tar xzf ADTS-31.5.3.1-Linux-x86_64.tar.gz
    cd ADTS-31.5.3.1-Linux-x86_64
    export ADTS_HOME="$HOME/.local/opt/adts-31.5.3.1"
    bash install --prefix "$ADTS_HOME" --offline ../ADTS-deps-cp312-Linux-x86_64.tar.gz
    export PATH="$ADTS_HOME/bin:$PATH"
    adts --version
    adts --check
    adts --self-test

Para ZIP, substitua tar por unzip. Se o sistema de extração não preservar permissões, bash install ainda funciona. Pelo Relay, junte as cinco partes em ordem em um diretório contendo só as partes desta edição.

    sha256sum -c PARTS.sha256
    cat ADTS-deps-cp312-Linux-x86_64.tar.gz.part0[0-4] > ADTS-deps-cp312-Linux-x86_64.tar.gz

A instalação sem --offline baixa do PyPI exclusivamente as wheels fixadas em WHEELS.sha256. Para operação sem internet use o pacote offline. Não execute no diretório extraído antes de instalar. Não instale em diretório existente. O instalador verifica SHA-256, instala as bibliotecas em lib/vendor e testa a carga antes de finalizar. Para mover a instalação inteira ajuste ADTS_HOME e PATH. Não misture árvores de versões diferentes. O comando --check verifica os arquivos e importa as dependências principais. O --self-test executa HF/STO-3G em H₂ e verifica a energia e uma componente do gradiente.

Para remover a instalação, use o mesmo interpretador e aponte para o prefixo exato.

    "$ADTS_HOME/install" --uninstall --prefix "$ADTS_HOME"

O desinstalador recusa diretórios sem registro, com arquivos adicionais, links ou arquivos modificados. Salve resultados fora do prefixo. Cache de compilação e cálculos permanecem fora da instalação. Não há atualização destrutiva. Instale cada nova versão em prefixo separado.
