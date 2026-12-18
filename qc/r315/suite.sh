#!/usr/bin/env bash
# Run on a frozen CORE tree, one thread per case.
set -eu
cd "$ROOT"
d=${FAST:-/dev/shm/r315}/suite
mkdir -p "$d"
for name in "$@";do
 case $name in
  NH3) spec=im01/inputs/integrated;;
  HCN) spec=im01/inputs/HCN;;
  peroxide) spec=im01/inputs/precision;;
  water) spec=im01w/inputs/integrated;;
  cis) spec=im01w/inputs/cis;;
  *) exit 2;;
 esac
 dst=$d/$name
 test ! -f "$dst/result.json" || continue
 test ! -d "$dst" || { echo "Interrupted $name, use --resume-from into fresh directory"; exit 1; }
 mkdir -p "$d/inputs"
 cp qc/im01/inputs/*.xyz "$d/inputs/"
 sed 's/nprocs 2/nprocs 1/' "qc/$spec.inp" >"$d/inputs/$name.inp"
 rc=0
 python research/im01/run315.py "$d/inputs/$name.inp" --out "$dst" >"$d/$name.log" 2>&1 || rc=$?
 echo "$name $rc"; tail -3 "$d/$name.log"
 test -f "$dst/result.json" || break
 if [ -f "$LAB/send" ];then
  echo "CORE EVD $name, rc=$rc. $(tail -n 2 "$d/$name.log"|cut -c1-175)" >"$LAB/$name.event.msg"
  bash "$LAB/send" "$LAB/$name.event.msg"
 fi
done
