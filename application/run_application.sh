#!/bin/bash
#SBATCH --job-name=app
#SBATCH --output=application/logs/%x_%A_%a.out
#SBATCH --time=48:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=1
#SBATCH --partition=dunsonlab,common,scavenger
#SBATCH --account=dunsonlab

# One job of the application (application_one_job.R). Submit from the project
# root; run_all_application.sh submits everything.
#
# Usage: run_application.sh METHODS MODE [K_LABELS]
#   METHODS   e.g. eb,bc,pca,rotate,fable,flash  or  glt
#   MODE      split   -> array task id = split, all K labels in K_LABELS in this job
#             splitk  -> array task id = (split - 1) * (number of K labels) + j,
#                        i.e. one job per split and per K label j of K_LABELS
#   K_LABELS  comma-separated, default all: k40,k50,...,k160,jic10,sqrtp
#
# Examples:
#   sbatch --array=1-50 application/run_application.sh eb,bc,pca,rotate,fable,flash split
#   sbatch --array=1-750 --mem=96G application/run_application.sh glt splitk
#   bash application/run_application.sh eb split k40      # locally: split 1, k = 40

set -euo pipefail

METHODS=${1:?methods}
MODE=${2:?mode (split or splitk)}
K_LABELS=${3:-k40,k50,k60,k70,k80,k90,k100,k110,k120,k130,k140,k150,k160,jic10,sqrtp}
TASK=${SLURM_ARRAY_TASK_ID:-1}

cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
if [ ! -f application/application_one_job.R ]; then
  echo "Run this from the project root (application/application_one_job.R not found in $(pwd))" >&2
  exit 1
fi

if command -v module >/dev/null 2>&1; then
  module load R/4.6.0
fi

# Cap the job's memory at 90% of what Slurm allocated, as for the simulations
if [ -n "${SLURM_MEM_PER_NODE:-}" ]; then
  ulimit -v $(( SLURM_MEM_PER_NODE * 1024 * 9 / 10 ))
elif [ -n "${SLURM_MEM_PER_CPU:-}" ]; then
  ulimit -v $(( SLURM_MEM_PER_CPU * ${SLURM_CPUS_PER_TASK:-1} * 1024 * 9 / 10 ))
fi
echo "memory limit (ulimit -v, KB): $(ulimit -v)"

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

IFS=',' read -r -a LABELS <<< "${K_LABELS}"
NK=${#LABELS[@]}
case "$MODE" in
  split)
    SPLIT=${TASK}
    K=${K_LABELS}
    ;;
  splitk)
    SPLIT=$(( (TASK - 1) / NK + 1 ))
    K=${LABELS[$(( (TASK - 1) % NK ))]}
    ;;
  *)
    echo "MODE must be split or splitk" >&2
    exit 1
    ;;
esac

echo "$(date) host=$(hostname) split=${SPLIT} methods=${METHODS} k=${K}"
Rscript application/application_one_job.R --split=${SPLIT} --methods=${METHODS} --k=${K}
status=$?
echo "$(date) finished (exit status ${status})"
# a failed R run marks the job FAILED in sacct
exit ${status}
