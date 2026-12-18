#!/bin/bash
set -eu
d=${FAST:-/dev/shm/r315}/solv_tests
python qc/r315/refine.py trans cis
for case in trans cis;do
 rc=0
 ./adts-r315 "qc/r315/inputs/${case}_SC02_590.inp" --out "$d/${case}590" --sc02 >"$d/${case}590.log" 2>&1 || rc=$?
 echo "$case $rc"
 tail -4 "$d/${case}590.log"
done
