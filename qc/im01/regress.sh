#!/bin/bash
set -euo pipefail
p="$LAB/raw/controls"
export PYTHONPATH="$ROOT/engine/R12:${PKG:-}"
git diff --exit-code 471749555694ffd48b4c5795d89dbcaf620f51c3 -- engine research/q021 ':!engine/R12/engine_r28.py' >"$p/base.diff"
python engine/R12/run_r314.py --version >"$p/version"
if [[ -f "${PKG:-}/test_integrated_r314.py" ]]; then
 cp "$PKG/test_integrated_r314.py" "$p/"
 python "$p/test_integrated_r314.py" > "$p/reg_integration.log" 2>&1
fi
python qc/q01/test_q01.py > "$p/reg_Q01.log" 2>&1
python qc/q02/test_q02.py > "$p/reg_Q02.log" 2>&1
python -m unittest discover -s qc -p test_qc.py > "$p/reg_qc.log" 2>&1
python qc/q021/test_recovery.py > "$p/reg_recovery.log" 2>&1
python qc/im01/test_scf.py >"$p/reg_scf.log" 2>&1
python qc/im01/test_input.py >"$p/reg_input.log" 2>&1
python qc/im01/test_stiff.py >"$p/reg_stiff.log" 2>&1
python qc/im01/test_monitor.py >"$p/reg_monitor.log" 2>&1
python qc/im01/test_paths.py >"$p/reg_paths.log" 2>&1
echo '487da9011942c2b19544315d96df77f4a9de128b04747cc25a5fa4379f4c547d  engine/R12/engine_r28.py' | sha256sum -c - >"$p/reg_native.log"
