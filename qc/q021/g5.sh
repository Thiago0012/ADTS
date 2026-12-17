#!/bin/bash
set -euo pipefail
cd "$ROOT"
p=$LAB/raw/G5
export PYTHONPATH="$ROOT/engine/R12:$PKG"
git diff --exit-code 0b92bdb2cae5515b95a8eb92051b0cc2c8966555 -- engine > "$p/engine.diff"
grep '  engine/' "$LAB/raw/G0/runtime" | sha256sum -c - >"$p/frozen.log"
python engine/R12/run_r314.py --version >"$p/version"
cp "$PKG/test_integrated_r314.py" "$p/"
python "$p/test_integrated_r314.py" > "$p/integration.log" 2>&1
python qc/q02/controls.py > "$p/controls.log" 2>&1
python qc/q01/test_q01.py > "$p/Q01.log" 2>&1
python qc/q02/test_q02.py > "$p/Q02.log" 2>&1
python -m unittest discover -s qc -p test_qc.py > "$p/qc.log" 2>&1
python qc/q021/test_recovery.py > "$p/recovery.log" 2>&1
