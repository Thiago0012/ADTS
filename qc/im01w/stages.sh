set -eu
p=qc/im01w/inputs
r=$LAB/raw
./adts-im01 "$p/saddle.inp" --out "$r/opt" --resume-from "$r/NH3" --replay-only >"$r/opt.log" 2>&1
./adts-im01 "$p/freq.inp" --out "$r/freq" --resume-from "$r/NH3" --from-ts "$r/opt/ts.json" --replay-only >"$r/freq.log" 2>&1
