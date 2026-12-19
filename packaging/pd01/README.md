# PD01 — geração controlada

O código científico em engine/ e research/ é a fonte imutável. Gere em checkout limpo da revisão de distribuição. Use CPython 3.12 Linux x86_64 e Git. build.py usa somente biblioteca padrão. Use um diretório de saída inexistente fora do checkout.

    d=packaging/pd01
    mkdir -p /tmp/pd-wheels
    bash "$d/release.sh" /tmp/pd-wheels /tmp/adts-release --fetch

Sem --fetch, use a pasta com as seis wheels da distribuição offline descompactada. O download para o mantenedor requer pip. A instalação no destino não requer pip pré-instalado. Para outra versão atualize version.json com a versão e a revisão científica de 40 caracteres, confira raízes e carregamento dinâmico em audit.py e revise a allowlist de JIT e as adaptações de infraestrutura em build.py. Atualize requisitos, hashes, documentação e exemplos quando aplicável. Não reutilize qualificações antigas. Use uma árvore sem mudanças locais em engine e research. Revise imports desconhecidos, exclusões e nomes de arquivos usados em fingerprints antes de publicar.

O coletor percorre inclusive imports em ramos opcionais, literais __import__, dependências carregadas de forma condicional e nomes de arquivos de referência. A união é conservadora. Recursões novas, imports por variável ou mudanças nos recursos externos exigem revisão humana. Os diretórios numéricos legados foram mantidos como namespace privado em lib porque participam de bootstrap, imports e identidade dos checkpoints. Dados de base em módulos Python permanecem junto do motor. O inventário registra hashes originais e hashes dos módulos adaptados. O ajuste de cache compara a AST contra a original com a única troca autorizada de cache. Não habilite cache indiscriminadamente nas rotinas que chamam R recursivamente. Testar necessariamente em processos distintos.

## Qualificação separada

Use uma instalação temporária sem outros arquivos. Para a comparação, use o mesmo CPython com as cinco dependências fixadas em ambiente limpo para upstream, executado sem PYTHONPATH. Para PD01 aponte para o prefixo já instalado. Isole a rede se o host permitir. Os testes são opt-in e criam arquivos, incluindo um checkpoint deliberadamente danificado em operational.py. Nunca indique como destino um diretório de produção.

    "$venv/bin/python" "$d/benchmark.py" "$original" "$tmp/original" original
    ADTS_CACHE="$tmp/cache" python3.12 "$d/benchmark.py" "$prefix" "$tmp/pd"
    ADTS_CACHE="$tmp/cache" bash "$d/io.sh" "$original" "$venv/bin/python" "$prefix" "$tmp/io"
    python3.12 "$d/compare.py" "$tmp/original" "$tmp/pd" "$tmp/io" "$tmp/stats"
    python3.12 "$d/operational.py" "$prefix" "$tmp/checks"

Os traces completos do strace são locais e podem conter dados de outros caminhos. Publique somente o resumo sanitizado. Compare também arquivos TAR e ZIP, recuperação, shell Slurm e desinstalação segura. A pré-release PD01 inclui relatório e evidências além dos arquivos gerados pelo script. Após selecionar os anexos finais regenere SHA256SUMS sobre todos eles. O script jamais publica sozinho.
