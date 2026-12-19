#!/bin/bash
# Submit every simulation setting to Slurm:
#   scenario 1-4  x  adapt_to_outcome F/T  x  sparse F/T  = 16 settings.
# Each setting is a job array of N_SIM seeds (one job per seed, run by
# run_simulation.sh -> simulation_one_seed.R), followed by a combine job that
# starts once the whole array has ended and merges the per-seed results into
# simulations/<scenario folder>/<result name>.csv.
#
# Run from the project root:
#   bash simulations/run_all_simulations.sh
# Options through environment variables, e.g.:
#   N_SIM=50 MAX_PARALLEL=20 bash simulations/run_all_simulations.sh
#   N_SIM      seeds per setting (default 50)
#   MAX_PARALLEL  if set, at most this many seeds of one setting run at once

set -euo pipefail

N_SIM=${N_SIM:-50}
MAX_PARALLEL=${MAX_PARALLEL:-}

if [ ! -f simulations/run_simulation.sh ]; then
  echo "Run this from the project root (simulations/run_simulation.sh not found in $(pwd))" >&2
  exit 1
fi
mkdir -p simulations/logs

ARRAY="1-${N_SIM}"
if [ -n "$MAX_PARALLEL" ]; then
  ARRAY="${ARRAY}%${MAX_PARALLEL}"
fi

for SCENARIO in 1 2 3 4; do
  for ADAPT in F T; do
    for SPARSE in F T; do
      NAME="sim_s${SCENARIO}_a${ADAPT}_sp${SPARSE}"

      ARRAY_ID=$(sbatch --parsable \
        --job-name="${NAME}" \
        --array="${ARRAY}" \
        --output="simulations/logs/${NAME}_%A_%a.out" \
        --export=ALL,N_SIM="${N_SIM}" \
        simulations/run_simulation.sh "${SCENARIO}" "${ADAPT}" "${SPARSE}")
      ARRAY_ID=${ARRAY_ID%%;*}

      COMBINE_ID=$(sbatch --parsable \
        --job-name="combine_${NAME}" \
        --dependency="afterany:${ARRAY_ID}" \
        --output="simulations/logs/combine_${NAME}_%j.out" \
        --time=01:00:00 --mem=4G \
        --export=ALL,N_SIM="${N_SIM}" \
        simulations/run_simulation.sh "${SCENARIO}" "${ADAPT}" "${SPARSE}" combine)
      COMBINE_ID=${COMBINE_ID%%;*}

      echo "${NAME}: seeds array job ${ARRAY_ID} (${ARRAY}), combine job ${COMBINE_ID}"
    done
  done
done
