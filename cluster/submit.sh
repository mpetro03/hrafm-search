#!/bin/bash
# Submit one Slurm job per molecule (a job array). Each molecule runs on one node.
#   bash cluster/submit.sh validation          # TOAT_exp TOAT-Cl-2Br H2Pc
#   bash cluster/submit.sh meteorites          # meteorite0 meteorite1 meteorite2
#   bash cluster/submit.sh all
#   bash cluster/submit.sh TOAT_exp meteorite0 # any list of folders in data/
# Settings (environment variables): CPUS=16 MEM=32G TIME=04:00:00 MINUTES=45 PARTITION=batch
# The search is deterministic (fixed seeds), so running the same molecule twice with the same settings gives the same answer.
set -euo pipefail
cd "$(dirname "$0")/.."
case "${1:-}" in
  validation) MOLS=(TOAT_exp TOAT-Cl-2Br H2Pc) ;;
  meteorites) MOLS=(meteorite0 meteorite1 meteorite2) ;;
  all)        MOLS=(TOAT_exp TOAT-Cl-2Br H2Pc meteorite0 meteorite1 meteorite2) ;;
  "")         echo "usage: bash cluster/submit.sh validation|meteorites|all|MOL..."; exit 1 ;;
  *)          MOLS=("$@") ;;
esac
LIST=runs/joblist_$(date +%Y%m%d_%H%M%S).txt; mkdir -p runs/slurm
for m in "${MOLS[@]}"; do
  [ -d "data/$m" ] || { echo "data/$m not found"; exit 1; }
  echo "$m"
done > "$LIST"
N=$(wc -l < "$LIST")
sbatch --array=1-"$N" \
  --job-name=hrafm --partition="${PARTITION:-batch}" \
  --nodes=1 --ntasks=1 --cpus-per-task="${CPUS:-16}" --mem="${MEM:-32G}" --time="${TIME:-04:00:00}" \
  --output=runs/slurm/%x_%A_%a.out \
  --export=ALL,MINUTES="${MINUTES:-45}",LIST="$LIST",REPO="$PWD" \
  --wrap='MOL=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST"); bash "$REPO/cluster/run_molecule.sh" "$MOL" "$MINUTES"'
echo "submitted $N tasks: $(tr '\n' ' ' < "$LIST")"
echo "watch: squeue -u \$USER    logs: runs/slurm/    results: runs/<molecule>_<jobid>_<task>/"
