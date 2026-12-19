# ADTS 31.5.3.1 • PD01 • Linux x86_64

[Baixar tudo em um ZIP, incluindo as dependências](https://github.com/Thiago0012/ADTS/archive/refs/heads/distribution/pd01-artifacts.zip) · [Manual](MANUAL.md) · [Relatório](REPORT.md) · [Código da distribuição](https://github.com/Thiago0012/ADTS/tree/47242c2da586038a93bde869f10cc1e480e88db2/packaging/pd01)

Extraia o ZIP completo em uma pasta vazia. Dentro da pasta extraída, com CPython 3.12 e Bash, execute os comandos abaixo. O script junta as cinco partes do pacote offline, valida os hashes e não requer rede. Se a pasta contiver só o ZIP pequeno da aplicação, obtenha primeiro o ZIP completo acima.

    bash join.sh
    tar xzf ADTS-31.5.3.1-Linux-x86_64.tar.gz
    cd ADTS-31.5.3.1-Linux-x86_64
    bash install --offline ../ADTS-deps-cp312-Linux-x86_64.tar.gz
    export PATH="$HOME/.local/opt/adts-31.5.3.1/bin:$PATH"
    adts --check
    adts --self-test

O TAR e o ZIP internos são formatos alternativos da aplicação. Veja [INSTALL.md](INSTALL.md) para instalação online, diretório personalizado e remoção segura. Pacotes específicos de Linux x86_64 com glibc ≥2.28. Lançamento experimental. A rama de artefatos é independente do histórico científico.
