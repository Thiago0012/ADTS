#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$(readlink -f "$0")")" && pwd)"
PYTHON="${ADTS_PYTHON:-python3}"
if [[ "${1:-}" == "--use-existing" && $# -eq 2 ]]; then
 PYTHON="$2"
 [[ -x "$PYTHON" ]] || { echo 'Informe o caminho absoluto de um Python executavel.' >&2; exit 2; }
 PYTHON="$(cd "$(dirname "$PYTHON")" && pwd)/$(basename "$PYTHON")"
elif [[ "${1:-}" == "--offline" && $# -eq 2 ]]; then
 WHEELS="$(cd "$2" && pwd)"
 "$PYTHON" -m venv "$ROOT/.venv"
 PYTHON="$ROOT/.venv/bin/python"
 "$PYTHON" -m pip install --no-index --find-links "$WHEELS" -r "$ROOT/requirements.txt"
elif [[ $# -eq 0 ]]; then
 "$PYTHON" -m venv "$ROOT/.venv"
 PYTHON="$ROOT/.venv/bin/python"
 "$PYTHON" -m pip install -r "$ROOT/requirements.txt"
else
 echo 'Uso: bash instalar.sh [--use-existing /caminho/venv/bin/python | --offline /caminho/wheelhouse]' >&2; exit 2
fi
"$PYTHON" -c 'import numpy, scipy, numba, threadpoolctl; print("Dependencias verificadas:",numpy.__version__,scipy.__version__,numba.__version__); assert (numpy.__version__,scipy.__version__,numba.__version__)==("2.3.5","1.17.0","0.65.1"), "Versoes diferentes de requirements.txt"'
printf '%s\n' "$PYTHON" > "$ROOT/.adts-python"
mkdir -p "$HOME/.local/bin"
if [[ ! -e "$HOME/.local/bin/adts" && ! -L "$HOME/.local/bin/adts" ]]; then
 ln -s "$ROOT/adts" "$HOME/.local/bin/adts"
else
 printf 'Um comando adts ja existe em ~/.local/bin. Nao foi substituido. Use o executavel abaixo.\n'
fi
ADTS_PYTHON="$PYTHON" "$ROOT/adts" --version
printf 'Executavel: %s/adts\n' "$ROOT"
printf 'Exemplo: %s/adts Rota_C.inp\n' "$ROOT"
