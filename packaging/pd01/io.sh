#!/bin/bash
# Original checkout, clean Python, PD01 prefix and empty evidence directory.
set -euo pipefail
src=$(realpath "$1"); py=$(realpath -s "$2"); pro=$(realpath "$3"); output=$(realpath "$4")
mkdir "$output"
cd "$output"
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
trace(){ local tag=$1;shift; strace -f -qq -s 350 -e trace=openat,read,write,connect,execve -o "$tag.trace" "$@" >"$tag.out" 2>&1; }
trace old "$py" "$src/research/im01/run315.py" "$pro/examples/h2.inp" --out old
trace pd "$pro/bin/adts" "$pro/examples/h2.inp" --out pd
