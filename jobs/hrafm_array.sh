#!/bin/bash
#SBATCH --job-name=hrafm
#SBATCH --partition=batch          # confirm with: sinfo -s
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16         # one molecule per task; little gain beyond ~16-32 cores
#SBATCH --mem=32G                  # 2 GB per core, generous for this code
#SBATCH --time=04:00:00            # ~1 h expected at 16 cores with a 45-min search budget; margin for larger molecules
#SBATCH --array=1-3
#SBATCH --output=runs/slurm/%x_%A_%a.out
# One array task per molecule. Submit from the repo root:
#   sbatch jobs/hrafm_array.sh                                   # the 3 validation molecules
#   sbatch --array=1-3 --export=ALL,SET=meteorites jobs/hrafm_array.sh
#   sbatch --array=1-6 --export=ALL,SET=all jobs/hrafm_array.sh
# Threads stay at 1 per process: the pipeline parallelises with one worker process per core.
set -euo pipefail
source ./config.sh
case "${SET:-validation}" in
  validation) MOLS=(TOAT_exp TOAT-Cl-2Br H2Pc) ;;
  meteorites) MOLS=(meteorite0 meteorite1 meteorite2) ;;
  all)        MOLS=(TOAT_exp TOAT-Cl-2Br H2Pc meteorite0 meteorite1 meteorite2) ;;
  *)          IFS=, read -ra MOLS <<< "$SET" ;;          # e.g. SET=TOAT_exp,meteorite0
esac
MOL=${MOLS[$((SLURM_ARRAY_TASK_ID-1))]}
export REPO=$PWD
bash cluster/run_molecule.sh "$MOL" "$MINUTES"
