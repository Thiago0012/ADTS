#!/usr/bin/env bash
set -euo pipefail
cd "$ROOT"
dest="$LAB/raw/G5"
mkdir "$dest"
export PYTHONPATH="$ROOT/engine/R12:$PKG"
cp "$PKG/test_integrated_r314.py" "$dest/"
cp "$PKG"/evidence/OPTTS/*/{benchmark_grid_r314,test_optts_r314,r22_local_reference}.py "$dest/"
cp "$PKG"/evidence/OPTTS/*/grid_benchmark.json "$dest/grid_P01.json"
git diff 53fc3bb84385f4246747a324dc0a28c744c149ff -- engine >"$dest/final.diff"
python engine/R12/run_r314.py --version >"$dest/version"
python "$dest/test_integrated_r314.py" >"$dest/integration.log" 2>&1
python "$dest/benchmark_grid_r314.py" >"$dest/grid.log" 2>&1
python qc/q02/controls.py >"$dest/controls.log" 2>&1
python qc/q02/valley.py >"$dest/valley.log" 2>&1
python qc/q02/replay.py >"$dest/replay.log" 2>&1
python qc/q01/test_q01.py >"$dest/Q01.log" 2>&1
python qc/q02/test_q02.py >"$dest/Q02.log" 2>&1
python -m unittest discover -s qc -p test_qc.py >"$dest/qc.log" 2>&1
python qc/q02/negative.py >"$dest/negative.log" 2>&1
