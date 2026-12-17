#!/bin/bash
# Fixed-core side-group run: the core is given, every edge site is tested with every group.
#   sbatch --export=ALL,MOL=TOAT_exp,CORE='O=c1c2cccc3c(=O)c4cccc5c(=O)c6cccc1c6n(c23)c45' run_core.sh
# MOL is a folder in data/ (scans are merged first), or set INPUT to a merged.npz from a finished run to skip merging:
#   sbatch --export=ALL,MOL=TOAT_exp,INPUT=runs/TOAT_8396081/merged.npz,CORE='...' run_core.sh
#SBATCH --job-name=hrafm-core
#SBATCH --partition=batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=%x_%j.out
OUT=runs_core/${MOL}_$SLURM_JOB_ID
source /cluster/home/mpetro03/miniconda3/etc/profile.d/conda.sh
conda activate /cluster/home/mpetro03/sokolovlab/conda_envs/hrafm
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NPROC=$SLURM_CPUS_PER_TASK
export PYTHONPATH=$PWD/cluster/shim AFM_LIBS=$PWD/code
echo "molecule $MOL  core $CORE  out $OUT"
python code_fixed/fixed_core.py "${INPUT:-data/$MOL}" "$OUT" --core "$CORE" --rounds ${ROUNDS:-2}
