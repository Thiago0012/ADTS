#!/usr/bin/env bash
set -eu
p=$LAB/raw/controls/final
mkdir -p "$p"
k=qc/im01/inputs
./adts-im01 "$k/integrated.inp" --out "$p/NH3" >"$p/NH3.log" 2>&1
for stage in freq irc; do
  ./adts-im01 "$k/$stage.inp" --out "$p/$stage" --from-ts "$p/NH3/ts.json" --resume-from "$p/NH3" --replay-only >"$p/$stage.log" 2>&1
done
./adts-im01 "$k/precision.inp" --out "$p/network" --resume-from "$LAB/raw/controls/one_shot_final" --replay-only >"$p/network.log" 2>&1
