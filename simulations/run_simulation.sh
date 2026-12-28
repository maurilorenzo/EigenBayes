#!/bin/bash
#SBATCH --job-name=eigenbayes_sim
#SBATCH --output=simulations/logs/%x_%A_%a.out
#SBATCH --time=48:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=1
#SBATCH --partition=dunsonlab,common,scavenger
#SBATCH --account=dunsonlab

# Launch the EigenBayes simulation for one setting.
# Submit from the project root (the R scripts use paths relative to it), and
# create the log folder first: mkdir -p simulations/logs
#
# Usage: run_simulation.sh [SCENARIO] [ADAPT_TO_OUTCOME] [SPARSE] [SEED]
#   SCENARIO 1-4, ADAPT_TO_OUTCOME T/F, SPARSE T/F; defaults 1 F F.
#   SEED: a number -> that seed only (simulation_one_seed.R)
#         all      -> all 50 seeds in this one job (simulations.R)
#         combine  -> merge the per-seed results (combine_seeds.R)
#         omitted  -> $SLURM_ARRAY_TASK_ID inside a job array, otherwise 1
#
# Examples:
#   sbatch --array=1-50 simulations/run_simulation.sh 3 T F    # 50 seeds, one job each
#   sbatch simulations/run_simulation.sh 3 T F 17              # seed 17 only
#   sbatch simulations/run_simulation.sh 3 T F all             # simulations.R, 50 seeds in one job
#   bash simulations/run_simulation.sh                         # locally: scenario 1, F, F, seed 1

set -euo pipefail

SCENARIO=${1:-1}
ADAPT=${2:-F}
SPARSE=${3:-F}
SEED=${4:-${SLURM_ARRAY_TASK_ID:-1}}
N_SIM=${N_SIM:-50}

cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
if [ ! -f simulations/simulation_one_seed.R ]; then
  echo "Run this from the project root (simulations/simulation_one_seed.R not found in $(pwd))" >&2
  exit 1
fi

# Load R on the cluster, e.g.:
if command -v module >/dev/null 2>&1; then
  module load R/4.6.0
fi

# Cap the job's memory at 90% of what Slurm allocated, so that an allocation
# beyond it fails inside R ("cannot allocate vector of size ...") and is
# handled by the R code (POET is then recorded as out of memory), instead of
# Slurm killing the whole job.
if [ -n "${SLURM_MEM_PER_NODE:-}" ]; then
  ulimit -v $(( SLURM_MEM_PER_NODE * 1024 * 9 / 10 ))
elif [ -n "${SLURM_MEM_PER_CPU:-}" ]; then
  ulimit -v $(( SLURM_MEM_PER_CPU * ${SLURM_CPUS_PER_TASK:-1} * 1024 * 9 / 10 ))
fi
echo "memory limit (ulimit -v, KB): $(ulimit -v)"

# Use the cores Slurm gives the job for the BLAS / OpenMP threads
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

ARGS="--scenario=${SCENARIO} --adapt_to_outcome=${ADAPT} --sparse=${SPARSE}"
# methods for the one-seed script: all (default) or e.g. METHODS=glt,unalce
METHODS=${METHODS:-all}
# serial dependence (one-seed and combine scripts): none (default), factors or errors
SERIAL=${SERIAL:-none}
# errors (one-seed and combine scripts): diag (default) or block (block-correlated, rho = 0.6)
RESID=${RESID:-diag}
echo "$(date) host=$(hostname) scenario=${SCENARIO} adapt_to_outcome=${ADAPT} sparse=${SPARSE} seed=${SEED} methods=${METHODS:-all} serial=${SERIAL} resid=${RESID}"

case "$SEED" in
  all)
    Rscript simulations/simulations.R ${ARGS}
    ;;
  combine)
    Rscript simulations/combine_seeds.R ${ARGS} --n_sim=${N_SIM} --serial=${SERIAL} --resid=${RESID}
    ;;
  *)
    Rscript simulations/simulation_one_seed.R ${ARGS} --seed=${SEED} --methods=${METHODS} --serial=${SERIAL} --resid=${RESID}
    ;;
esac
status=$?

echo "$(date) finished (exit status ${status})"
# a failed R run marks the job FAILED in sacct
exit ${status}
