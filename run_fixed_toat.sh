#!/bin/bash
# Test of the fixed code on TOAT only. Same settings as the baseline TOAT job.
#   sbatch run_fixed_toat.sh
#SBATCH --job-name=hrafm-fixed-toat
#SBATCH --partition=batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=%x_%j.out
OUT=runs_fixed/TOAT_exp_$SLURM_JOB_ID
source /cluster/home/mpetro03/miniconda3/etc/profile.d/conda.sh
conda activate /cluster/home/mpetro03/sokolovlab/conda_envs/hrafm
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NPROC=$SLURM_CPUS_PER_TASK
export PYTHONPATH=$PWD/cluster/shim AFM_LIBS=$PWD/code      # engines built next to the original code
python code_fixed/run_pipeline.py data/TOAT_exp $OUT --minutes 45
python validation/validate.py $OUT TOAT_exp --code code_fixed
