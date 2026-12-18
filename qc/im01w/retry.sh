#!/usr/bin/env bash
set -eu
r=$LAB/raw
case "$1" in
cis) extra=();;
SiH2O_path) extra=(--from-ts "$r/SiH2O_nonplanar/ts.json");;
*) exit 1;;
esac
p=$1
test ! -d "$r/${p}_restart"
grep -q 'SCF failed residual' "$r/$p.log"
./adts-im01 "qc/im01w/inputs/$p.inp" --out "$r/${p}_restart" --resume-from "$r/$p" "${extra[@]}" >"$r/${p}_restart.log" 2>&1 || { cat "$r/${p}_restart.log"; exit 2; }
cat "$r/${p}_restart.log"
