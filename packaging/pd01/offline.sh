#!/bin/bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
dir=$(realpath "$1")
out=$(realpath "$2")
mkdir -p "$dir" "$out"
if [[ ${3:-} = --fetch ]]; then
    python3.12 -m pip download --only-binary=:all: --no-cache-dir --no-deps --dest "$dir" -r "$here/requirements.txt" pip==25.3
fi
cd "$dir"
sha256sum --strict -c "$here/WHEELS.sha256"
cut -c67- "$here/WHEELS.sha256" | tar --owner=0 --group=0 --mtime=@0 --mode=644 -cf - -T - | gzip -n -1 >"$out/ADTS-deps-cp312-Linux-x86_64.tar.gz"
