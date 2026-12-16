#!/bin/bash
# Run from repository root after exporting the ADTS Python environment.
set -eu
D=${1:?new results directory}
mkdir -p "$D"
export PYTHONDONTWRITEBYTECODE=1 NUMBA_NUM_THREADS=2 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export NUMBA_CACHE_DIR="$D/cache"
case "${2:-all}" in
  all)
    bash qc/sc01/suite.sh "$D" first
    bash qc/sc01/suite.sh "$D" checks
    bash qc/sc01/suite.sh "$D" validation
    bash qc/sc01/suite.sh "$D" xc
    bash qc/sc01/suite.sh "$D" cost
    ;;
  first)
    python -u qc/sc01/native.py "$D/native" H2O_HF_590:orig H2O_HF_974:orig Si_B_HF_590:orig Si_B_HF_974:orig Si_HF_590:orig Si_HF_974:orig >"$D/first.log" 2>&1
    ;;
  checks)
    python qc/sc01/test_sc01.py "$D" >"$D/math.log" 2>&1
    python qc/test_qc.py >"$D/qc.log" 2>&1
    ;;
  validation)
    python -u qc/sc01/native.py "$D/native" H2O_HF_590:perm,path,fd H2O_PBE_974:orig,perm,rot,fd NH3_PBE0_974:orig,perm,rot,fd Si_B_HF_590:perm,path Si_HF_974:perm,rot Si_HF_590:fd Si_PBE0_590:orig,rot Si_gas_A:orig SN2_HF_974:orig,rot,fd >"$D/validation.log" 2>&1
    ;;
  xc)
    python -u qc/sc01/native.py "$D/native" H2O_PBE_590:orig H2O_PBE_XC65_590:orig H2O_PBE_XC65_974:orig >"$D/xc.log" 2>&1
    ;;
  cost)
    python -u qc/sc01/cost.py "$D" >"$D/cost.log" 2>&1
    ;;
  smoke)
    python engine/R12/run_sc01.py qc/sc01/inputs/NH3_OPT.inp --output-dir "$D/opt" >"$D/opt.log" 2>&1
    ;;
  *) exit 2 ;;
esac
