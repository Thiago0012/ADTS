#!/usr/bin/env bash
# Standalone paired test, never reuse a native EVR record in the EVD protocol.
set -euo pipefail
cd "$ROOT"
test ! -e "$LAB/evd"
mkdir "$LAB/evd"
cp -a engine research adts-im01 "$LAB/evd/"
python - <<'PY'
import os, pathlib,hashlib
p=pathlib.Path(os.environ['LAB'])/'evd/engine/R12/engine_r28.py'
src=p.read_bytes()
assert hashlib.sha256(src).hexdigest()=='487da9011942c2b19544315d96df77f4a9de128b04747cc25a5fa4379f4c547d'
assert src.count(b's,U=eigh(S)')==1
p.write_bytes(src.replace(b's,U=eigh(S)',b"s,U=eigh(S,driver='evd')"))
PY
r="$LAB/raw"
diff -u --label a/engine/R12/engine_r28.py --label b/engine/R12/engine_r28.py engine/R12/engine_r28.py "$LAB/evd/engine/R12/engine_r28.py" >"$r/IM01W_EVD.diff" || test "$?" == 1
exe="$LAB/evd/adts-im01"
p=qc/im01w/inputs
launch() {
  local name="$1" input="$2" rc=0
  shift 2
  "$exe" "$p/$input.inp" --out "$r/$name" "$@" >"$r/$name.log" 2>&1 || rc=$?
  echo "$name $rc"
  PYTHONPATH=qc/im01w python -c 'import sys;from record import record;record(sys.argv[1])' "$name"
  return "$rc"
}
launch cis_evd cis &
pid=$!
if launch SiH2O_evd_ts SiH2O_nonplanar; then
  launch SiH2O_evd_path SiH2O_path --from-ts "$r/SiH2O_evd_ts/ts.json" --resume-from "$r/SiH2O_evd_ts" || true
fi
wait "$pid"
