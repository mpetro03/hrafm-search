#!/bin/bash
# Rerun every molecule with the fixed code (code_fixed/). Same settings as the baseline, so results compare.
#   sbatch run_fixed.sh
#SBATCH --job-name=hrafm-fixed
#SBATCH --partition=batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --array=0-5
#SBATCH --output=%x_%A_%a.out
MOLS=(TOAT_exp TOAT-Cl-2Br H2Pc meteorite0 meteorite1 meteorite2)
MOL=${MOLS[$SLURM_ARRAY_TASK_ID]}
OUT=runs_fixed/${MOL}_${SLURM_ARRAY_JOB_ID}
source /cluster/home/mpetro03/miniconda3/etc/profile.d/conda.sh
conda activate /cluster/home/mpetro03/sokolovlab/conda_envs/hrafm
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NPROC=$SLURM_CPUS_PER_TASK
export PYTHONPATH=$PWD/cluster/shim AFM_LIBS=$PWD/code      # engines built next to the original code
echo "molecule $MOL  out $OUT  (fixed code)"
python code_fixed/run_pipeline.py data/$MOL $OUT --minutes 45
python validation/validate.py $OUT $MOL --code code_fixed
