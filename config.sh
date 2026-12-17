# Cluster settings, sourced by cluster/env.sh and the job scripts. Edit here, not in the scripts.
export ENV_DIR=/cluster/home/mpetro03/sokolovlab/conda_envs     # conda envs live here
export ENV_NAME=hrafm
export HRAFM_ENV="$ENV_DIR/$ENV_NAME"
# Path to conda.sh; left empty, the scripts find conda themselves (module, or ~/miniforge3)
export CONDA_SH=${CONDA_SH:-}
export MINUTES=${MINUTES:-45}                                    # search budget per molecule (--minutes)
