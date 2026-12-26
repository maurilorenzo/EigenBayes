#!/bin/bash
# Submit the whole application to Slurm (run from the project root):
#   bash application/run_all_application.sh
#
#   fast   eb, bc, pca, rotate (all K labels) + fable, flash: one job per split
#   mgsp       one job per split (10,000 iterations / 6,000 burn-in)
#   mgsp3000   one job per split (3,000 iterations / 1,000 burn-in)
#   mgsp5000   one job per split (5,000 iterations / 2,500 burn-in)
#   glt    one job per split and per K label
#   poet   one job per split and per K label: C = 0.5, or the data-driven C
#          (POETCmin + 0.1) if the C = 0.5 covariance is not positive definite
#   poetdd one job per split and per K label, data-driven C (POETCmin + 0.1)
#   ebcd   one job per split and per K label
#
# Options through environment variables, e.g.
#   GROUPS_RUN=glt,ebcd N_SPLITS=50 MAX_PARALLEL=100 bash application/run_all_application.sh
#   GROUPS_RUN    which of fast,mgsp,mgsp3000,mgsp5000,glt,ebcd,poet,poetdd to submit (default all eight)
#   N_SPLITS      number of random splits (default 50)
#   K_LABELS      K labels for eb, bc, pca, rotate, glt, ebcd, poet, poetdd
#                 (default k40,...,k160,jic10,sqrtp)
#   MAX_PARALLEL  if set, at most this many tasks of one array run at once
#   MEM_FAST, MEM_MGSP, MEM_MGSP3000, MEM_MGSP5000, MEM_GLT, MEM_EBCD, MEM_POET, MEM_POETDD   memory per job
#                 (default 32G, 32G, 8G, 8G, 96G, 32G, 16G, 16G; MGSP peaked at 2.2 GB on split 1)

set -euo pipefail

GROUPS_RUN=${GROUPS_RUN:-fast,mgsp,mgsp3000,mgsp5000,glt,ebcd,poet,poetdd}
N_SPLITS=${N_SPLITS:-50}
K_LABELS=${K_LABELS:-k40,k50,k60,k70,k80,k90,k100,k110,k120,k130,k140,k150,k160,jic10,sqrtp}
MAX_PARALLEL=${MAX_PARALLEL:-}
MEM_FAST=${MEM_FAST:-32G}
MEM_MGSP=${MEM_MGSP:-32G}
MEM_MGSP3000=${MEM_MGSP3000:-8G}
MEM_MGSP5000=${MEM_MGSP5000:-8G}
MEM_GLT=${MEM_GLT:-96G}
MEM_EBCD=${MEM_EBCD:-32G}
MEM_POET=${MEM_POET:-16G}
MEM_POETDD=${MEM_POETDD:-16G}

if [ ! -f application/run_application.sh ]; then
  echo "Run this from the project root (application/run_application.sh not found in $(pwd))" >&2
  exit 1
fi
mkdir -p application/logs

IFS=',' read -r -a LABELS <<< "${K_LABELS}"
NK=${#LABELS[@]}
limit(){ if [ -n "$MAX_PARALLEL" ]; then echo "$1%${MAX_PARALLEL}"; else echo "$1"; fi; }

submit(){  # name methods mode array mem
  local id
  id=$(sbatch --parsable --job-name="app_$1" --array="$(limit "$4")" --mem="$5" \
    --output="application/logs/app_$1_%A_%a.out" \
    application/run_application.sh "$2" "$3" "${K_LABELS}")
  echo "app_$1: array job ${id%%;*} (tasks $4, mem $5)"
}

for G in ${GROUPS_RUN//,/ }; do
  case "$G" in
    fast) submit fast eb,bc,pca,rotate,fable,flash split "1-${N_SPLITS}" "${MEM_FAST}" ;;
    mgsp) submit mgsp mgsp split "1-${N_SPLITS}" "${MEM_MGSP}" ;;
    mgsp3000) submit mgsp3000 mgsp3000 split "1-${N_SPLITS}" "${MEM_MGSP3000}" ;;
    mgsp5000) submit mgsp5000 mgsp5000 split "1-${N_SPLITS}" "${MEM_MGSP5000}" ;;
    glt)  submit glt glt splitk "1-$(( N_SPLITS * NK ))" "${MEM_GLT}" ;;
    ebcd) submit ebcd ebcd splitk "1-$(( N_SPLITS * NK ))" "${MEM_EBCD}" ;;
    poet) submit poet poet splitk "1-$(( N_SPLITS * NK ))" "${MEM_POET}" ;;
    poetdd) submit poetdd poetdd splitk "1-$(( N_SPLITS * NK ))" "${MEM_POETDD}" ;;
    *) echo "unknown group $G (use fast, mgsp, mgsp3000, mgsp5000, glt, ebcd, poet, poetdd)" >&2; exit 1 ;;
  esac
done
