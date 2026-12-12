#!/bin/bash
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "$(readlink -f -- "$0")")" && pwd -P)"
if [[ $# -gt 1 || ( $# -eq 1 && "$1" != --link ) ]]; then
    echo 'Usage: bash instalar.sh [--link]' >&2; exit 2
fi
[[ $(uname -s) == Linux && $(uname -m) == x86_64 ]] || { echo 'ADTS requires Linux x86_64.' >&2; exit 2; }
echo 'ADTS 0.26 R14 | Verifying release integrity...'
(cd "$ROOT" && sha256sum --quiet -c SHA256SUMS)
"$ROOT/adts" --version
if [[ "${1:-}" == --link ]]; then
    mkdir -p -- "$HOME/.local/bin"
    LINK="$HOME/.local/bin/adts-0.26"
    if [[ -e "$LINK" || -L "$LINK" ]]; then
        if [[ "$(readlink -f -- "$LINK")" != "$ROOT/adts" ]]; then
            echo "Existing $LINK left unchanged; use $ROOT/adts." >&2
            exit 3
        fi
    else
        ln -s -- "$ROOT/adts" "$LINK"
    fi
    echo "Versioned command: $LINK"
fi
printf 'Installation verified.\nExecutable: %s/adts\nNo pip, system Python, internet or administrator privileges required.\nRun adts selftest in a compute allocation before scientific use.\n' "$ROOT"
