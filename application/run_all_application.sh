#!/bin/bash
# Submit the whole application to Slurm (run from the project root):
#   bash application/run_all_application.sh
#
#   fast   eb, bc, pca, rotate (all K labels) + fable, flash: one job per split
#   mgsp   one job per split
#   glt    one job per split and per K label
#   ebcd   one job per split and per K label
#
# Options through environment variables, e.g.
#   GROUPS_RUN=glt,ebcd N_SPLITS=50 MAX_PARALLEL=100 bash application/run_all_application.sh
#   GROUPS_RUN    which of fast,mgsp,glt,ebcd to submit (default all four)
#   N_SPLITS      number of random splits (default 50)
#   K_LABELS      K labels for eb, bc, pca, rotate, glt, ebcd
#                 (default k40,...,k160,jic10,sqrtp)
#   MAX_PARALLEL  if set, at most this many tasks of one array run at once
#   MEM_FAST, MEM_MGSP, MEM_GLT, MEM_EBCD   memory per job (default 32G, 32G, 96G, 32G)

set -euo pipefail

GROUPS_RUN=${GROUPS_RUN:-fast,mgsp,glt,ebcd}
N_SPLITS=${N_SPLITS:-50}
K_LABELS=${K_LABELS:-k40,k50,k60,k70,k80,k90,k100,k110,k120,k130,k140,k150,k160,jic10,sqrtp}
MAX_PARALLEL=${MAX_PARALLEL:-}
MEM_FAST=${MEM_FAST:-32G}
MEM_MGSP=${MEM_MGSP:-32G}
MEM_GLT=${MEM_GLT:-96G}
MEM_EBCD=${MEM_EBCD:-32G}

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
    glt)  submit glt glt splitk "1-$(( N_SPLITS * NK ))" "${MEM_GLT}" ;;
    ebcd) submit ebcd ebcd splitk "1-$(( N_SPLITS * NK ))" "${MEM_EBCD}" ;;
    *) echo "unknown group $G (use fast, mgsp, glt, ebcd)" >&2; exit 1 ;;
  esac
done
