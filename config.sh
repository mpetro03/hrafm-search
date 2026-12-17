# Cluster settings, sourced by cluster/env.sh and the job scripts. Edit here, not in the scripts.
export ENV_DIR=/cluster/home/mpetro03/sokolovlab/conda_envs     # conda envs live here
export ENV_NAME=hrafm
export HRAFM_ENV="$ENV_DIR/$ENV_NAME"
# Your miniconda; the env is created by path (-p), so `conda env list` won't show it by name
export CONDA_SH=${CONDA_SH:-/cluster/home/mpetro03/miniconda3/etc/profile.d/conda.sh}
export MINUTES=${MINUTES:-45}                                    # search budget per molecule (--minutes)
