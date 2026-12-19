#!/bin/bash
# Run after extracting the complete PD01 artifact archive, before going offline.
set -euo pipefail
cd "$(dirname "$0")"
target=ADTS-deps-cp312-Linux-x86_64.tar.gz
sha256sum -c PARTS.sha256
if [[ ! -e $target && ! -L $target ]]; then
    tmp=$(mktemp .pd01.XXXXXXXX)
    trap 'rm -f -- "$tmp"' EXIT
    cat "$target".part0[0-4] >"$tmp"
    echo "$(awk -v f="$target" '$2==f{print $1}' SHA256SUMS)  $tmp" | sha256sum -c -
    ln "$tmp" "$target"
fi
sha256sum --check SHA256SUMS
