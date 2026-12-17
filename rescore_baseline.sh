#!/bin/bash
# Apply the report fixes to every finished baseline run in runs/ (no new search; minutes per molecule).
#   sbatch rescore_baseline.sh
#SBATCH --job-name=hrafm-rescore
#SBATCH --partition=batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=8G
#SBATCH --time=01:30:00
#SBATCH --output=%x_%j.out
source /cluster/home/mpetro03/miniconda3/etc/profile.d/conda.sh
conda activate /cluster/home/mpetro03/sokolovlab/conda_envs/hrafm
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NPROC=$SLURM_CPUS_PER_TASK
export PYTHONPATH=$PWD/cluster/shim AFM_LIBS=$PWD/code
for RUN in runs/*/; do
  RUN=${RUN%/}; [ -f "$RUN/work/grow.out" ] && [ -f "$RUN/merged.npz" ] || { echo "skip $RUN (unfinished)"; continue; }
  MOL=$(basename "$RUN"); MOL=${MOL%_*}; [ "$MOL" = TOAT ] && MOL=TOAT_exp   # runs/<molecule>_<jobid>; the TOAT job was named TOAT_<id>
  echo "== rescoring $RUN ($MOL)"
  python code_fixed/rescore.py "$RUN" && python validation/validate.py "$RUN" "$MOL" --code code_fixed --file structures_rescored.json
done
