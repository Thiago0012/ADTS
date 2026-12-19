#!/bin/bash
# Clean source worktree, output outside it. No posting and no molecular jobs.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
wheels=$(realpath "$1")
out=$(realpath -m "$2")
mkdir "$out"
python3.12 -B "$here/build.py" "$out"
bash "$here/offline.sh" "$wheels" "$out" "${3:-}"
cp "$here"/docs/*.md "$here"/slurm/npad.sbatch "$out/"
cd "$out"
sha256sum ADTS* *.md npad.sbatch >SHA256SUMS
sha256sum -c SHA256SUMS
