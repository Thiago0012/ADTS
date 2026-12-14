#!/bin/bash
# Clone a verified original R14; never change the source installation.
set -euo pipefail
[[ $# -eq 2 ]] || { echo 'Uso: bash aplicar.sh /caminho/ADTS-0.26-R14-linux-x86_64 /caminho/ADTS-0.33-R21-MATH-linux-x86_64' >&2; exit 2; }
ROOT="$(cd -- "$(dirname -- "$(readlink -f -- "$0")")" && pwd -P)"
SRC="$(cd -- "$1" && pwd -P)"
DEST="$(realpath -m -- "$2")"
[[ ! -e "$DEST" && ! -L "$DEST" && "$DEST/" != "$SRC/"* ]] || { echo 'Destino deve ser novo e fora da instalação R14.' >&2; exit 2; }
[[ -d "$(dirname -- "$DEST")" ]] || { echo 'Diretório pai do destino deve existir.' >&2; exit 2; }
[[ $(sha256sum "$SRC/SHA256SUMS" | cut -d' ' -f1) == 199227d1e946c08c40f058e37690d082422c8800a3f748fee3d8c4372d5f3344 ]] || { echo 'Manifesto não corresponde à distribuição R14 original.' >&2; exit 3; }
(cd "$SRC" && sha256sum --quiet -c SHA256SUMS)
(cd "$ROOT/overlay" && sha256sum --quiet -c ../PATCH_SHA256SUMS)
# Only distribution files in the original manifest are copied. No jobs, user outputs or checkpoints.
TMP=$(mktemp -d -- "$(dirname -- "$DEST")/.adts-solv-install.XXXXXXXX")
trap 'rm -rf -- "$TMP"' EXIT
# sha256sum uses GNU two-space mode; source paths do not include newlines.
(cd "$SRC" && awk '{print substr($0,67)}' SHA256SUMS | tar -cf - -T -) | (cd "$TMP" && tar -xf -)
cp -a -- "$ROOT/overlay/." "$TMP/"
(cd "$TMP" && find . -type f ! -path './SHA256SUMS' -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS)
(cd "$TMP" && sha256sum --quiet -c SHA256SUMS)
"$TMP/adts" --version
mv -T -- "$TMP" "$DEST"
trap - EXIT
printf 'Instalação R21-MATH criada: %s\nR14 original preservado.\n' "$DEST"
