#!/bin/bash
#SBATCH --job-name=ADTS_ENGRAD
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
# Match the exact input nprocs; the benchmark directory names are t4/t8/t16/t32.
expected=$(awk 'tolower($1)=="nprocs" {print $2; exit}' RC_benchmark.inp)
[[ "$expected" == "$SLURM_CPUS_PER_TASK" ]] || { echo "CPU allocation $SLURM_CPUS_PER_TASK does not match input $expected" >&2; exit 2; }
export NUMBA_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
if [[ -n "${ADTS_SCRATCH:-}" && ( ! -d "$ADTS_SCRATCH" || ! -w "$ADTS_SCRATCH" ) ]]; then
    echo 'ADTS_SCRATCH must be an existing writable directory on the compute node.' >&2; exit 2
fi
printf 'ADTS allocation: %s CPUs; Slurm memory %s MiB\n' "$SLURM_CPUS_PER_TASK" "${SLURM_MEM_PER_NODE:-unknown}"
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" "$ADTS_HOME/adts" doctor
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" "$ADTS_HOME/adts" RC_benchmark.inp --plan
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" "$ADTS_HOME/adts" RC_benchmark.inp
