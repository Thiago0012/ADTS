#!/bin/bash
#SBATCH --job-name=ADTS_check
#SBATCH --partition=intel-128
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=slurm-%j.out
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
: "${ADTS_HOME:=$HOME/programas_quimica/ADTS-0.26-R14-linux-x86_64}"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OPENBLAS_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export NUMBA_NUM_THREADS="$SLURM_CPUS_PER_TASK"
"$ADTS_HOME/adts" --version
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" "$ADTS_HOME/adts" doctor
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" "$ADTS_HOME/adts" selftest --gradient
