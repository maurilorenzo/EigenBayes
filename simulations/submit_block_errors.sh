#!/bin/bash
# Block-correlated errors (rho = 0.4, blocks of 5): cancel any running or queued block
# jobs, move earlier block results (folders 41-52) and logs to simulations/block_rho06,
# then submit 50 seeds for the iid, adapt and sparse loadings x scenarios 1-4, each
# array followed by its combine job. Run from the project root, after git pull:
#   bash simulations/submit_block_errors.sh

cd "$(dirname "$0")/.." || exit 1

if ! grep -q "block_rho <- 0.4" simulations/simulation_one_seed.R; then
  echo "STOP: simulation_one_seed.R does not have rho = 0.4 (git pull first), nothing done"
  exit 1
fi

# 1. cancel any remaining block jobs (simulations and combine)
squeue -u lm471 -h -o "%A %j" | grep "_block" | awk '{print $1}' | sort -u | xargs -r scancel
sleep 30
echo "block jobs left: $(squeue -u lm471 -h -o '%j' | grep -c '_block')"

# 2. move the rho = 0.6 results and logs aside (only what has not been moved yet)
mkdir -p simulations/block_rho06/logs
for f in $(seq 41 52); do
  if [ -d simulations/$f ]; then
    if [ -e simulations/block_rho06/$f ]; then
      echo "simulations/$f not moved: block_rho06/$f already exists"
    else
      mv simulations/$f simulations/block_rho06/
    fi
  fi
done
mv simulations/logs/*_block_* simulations/block_rho06/logs/ 2>/dev/null
echo "rho = 0.6 folders kept: $(ls simulations/block_rho06 | tr '\n' ' ')"

# 3. submit rho = 0.4: iid, adapt, sparse loadings x 4 (n, p)
M=fable+bc+eb+rotate+pca+flash+poet+mgsp3000
for CFG in "F F" "T F" "F T"; do
  set -- $CFG; A=$1; P=$2
  for S in 1 2 3 4; do
    N="sim_s${S}_a${A}_sp${P}_block"
    ID=$(sbatch --parsable --job-name="$N" \
      --array=1-50 --mem=20G \
      --output="simulations/logs/${N}_%A_%a.out" \
      --export=ALL,METHODS=$M,RESID=block,N_SIM=50 \
      simulations/run_simulation.sh $S $A $P)
    ID=${ID%%;*}
    sbatch --parsable --job-name="combine_$N" \
      --dependency="afterany:$ID" \
      --output="simulations/logs/combine_${N}_%j.out" \
      --time=01:00:00 --mem=4G \
      --export=ALL,RESID=block,N_SIM=50 \
      simulations/run_simulation.sh $S $A $P combine >/dev/null
    echo "$N: array $ID"
  done
done
echo "block jobs now queued: $(squeue -u lm471 -h -o '%j' | grep -c '_block')"
