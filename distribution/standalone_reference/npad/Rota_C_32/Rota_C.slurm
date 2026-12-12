#!/bin/bash
#SBATCH --job-name=ADTS_Rota_C
#SBATCH --partition=intel-128
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=112G
#SBATCH --time=2-00:00:00
#SBATCH --output=slurm-%j.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
: "${ADTS_HOME:=$HOME/programas_quimica/ADTS-0.26-R14-linux-x86_64}"
# Set ADTS_SCRATCH to an existing, authorized scratch directory before submission if needed.
# Default scratch is in the job's .adts_work directory. No heavy jobs on login nodes.
[[ "$SLURM_CPUS_PER_TASK" == 32 ]] || { echo 'Rota_C.inp requests 32 CPUs' >&2; exit 2; }
export NUMBA_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
if [[ -n "${ADTS_SCRATCH:-}" && ( ! -d "$ADTS_SCRATCH" || ! -w "$ADTS_SCRATCH" ) ]]; then
    echo 'ADTS_SCRATCH must be an existing writable directory on the compute node.' >&2; exit 2
fi
printf 'ADTS allocation: %s CPUs; Slurm memory %s MiB\n' "$SLURM_CPUS_PER_TASK" "${SLURM_MEM_PER_NODE:-unknown}"
export OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK"
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" "$ADTS_HOME/adts" doctor
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" "$ADTS_HOME/adts" Rota_C.inp --plan
args=(Rota_C.inp)
if [[ "${ADTS_RESUME:-0}" == 1 ]]; then args+=(--resume); fi
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" "$ADTS_HOME/adts" "${args[@]}"
