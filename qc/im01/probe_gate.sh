#!/bin/bash
set -eu
p=$LAB/raw
d=$p/audit/extended
mkdir -p "$d"
k=qc/im01/inputs
./adts-im01 "$k/integrated.inp" --out "$d/NH3" --resume-from "$p/controls/final/NH3" > "$d/nh.log" 2>&1
./adts-im01 "$k/irc.inp" --from-ts "$d/NH3/ts.json" --out "$d/irc" --resume-from "$d/NH3" --replay-only > "$d/irc.log" 2>&1
./adts-im01 "$k/precision.inp" --out "$d/network" --resume-from "$p/controls/one_shot_final" > "$d/network.log" 2>&1
./adts-im01 "$k/precision.inp" --out "$d/replay" --resume-from "$d/network" --replay-only > "$d/replay.log" 2>&1
