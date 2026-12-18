#!/bin/bash
set -eu
cd "$ROOT"
src=${FAST:-/dev/shm/r315}/suite
for drv in evd evr; do
 d=$src/replay2_$drv
 rc=0
 python research/im01/run315.py "$src/inputs/NH3.inp" --out "$d" --overlap-driver "$drv" --resume-from "$src/NH3" --replay-only >"$d.log" 2>&1 || rc=$?
 echo "$drv replay $rc"
 if [[ $drv == evr ]]; then
  test "$rc" -ne 0
  grep -q 'checkpoint protocol mismatch' "$d.log" "$d/result.json"
 else
  test "$rc" = 0
  grep 'connected 0 new E/g, 450 imported' "$d.log"
 fi
done
