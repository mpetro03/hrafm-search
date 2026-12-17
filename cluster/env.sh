# Sourced by the job scripts. Activates the environment and points the pipeline at the engines.
_R=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
[ -f "$_R/config.sh" ] && source "$_R/config.sh"
ENV_NAME=${ENV_NAME:-hrafm}
ENV_DIR=${ENV_DIR:-/cluster/home/mpetro03/sokolovlab/conda_envs}
[ -n "${CONDA_SH:-}" ] && source "$CONDA_SH"
conda activate "$ENV_DIR/$ENV_NAME"
export REPO=${REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
export AFM_LIBS="$REPO/engines"                     # run_pipeline.py copies PP.so and colever.so from here
export PYTHONPATH="$REPO/cluster/shim${PYTHONPATH:+:$PYTHONPATH}"   # os.cpu_count() = cores given to the job
export NPROC=${SLURM_CPUS_PER_TASK:-$(nproc)}       # afmsolve.py reads this
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
