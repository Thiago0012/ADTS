#!/bin/bash
#SBATCH --job-name=adts
#SBATCH --partition=intel-128
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:30:00
#SBATCH --signal=B:USR1@120
#SBATCH --output=adts-%j.out
#SBATCH --error=adts-%j.err
set -euo pipefail
umask 077
: "${ADTS_HOME:?Export ADTS_HOME before sbatch}"
cd "${SLURM_SUBMIT_DIR:-$PWD}"
if [[ -n ${SLURM_TMPDIR:-} ]]; then export ADTS_SCRATCH="$SLURM_TMPDIR"; fi
stem=$(basename "${1:?input.inp required}" .inp)
exec "$ADTS_HOME/bin/adts" "$@" --level restart --out "$stem.${SLURM_JOB_ID:?}.${SLURM_RESTART_COUNT:-0}.adts"
