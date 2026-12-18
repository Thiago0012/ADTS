#!/bin/bash
set -u
p=$LAB/raw/controls
file=qc/im01/inputs/NH3.inp
for task in optts full freq connect; do
  dest=$p/NH3_$task
  args=()
  if [[ "$task" = connect || "$task" = freq ]]; then args=(--from-ts "$p/NH3_optts/ts.json"); fi
  if ! test -e "$dest"; then
    python research/im01/run.py "$file" --task "$task" --optimizer AB --out "$dest" "${args[@]}" >"$dest.log" 2>&1
    echo "$task $?"
    tail -2 "$dest.log"
  fi
done
