#!/bin/bash -l
# One-time setup on the cluster. Run from the repo root on a login node:
#     bash cluster/setup_env.sh
# Creates the conda environment "hrafm" and builds the two simulation engines into engines/.
set -euo pipefail
cd "$(dirname "$0")/.."
[ -f config.sh ] && source config.sh
[ -n "${CONDA_SH:-}" ] && source "$CONDA_SH"
ENV_NAME=${ENV_NAME:-hrafm}
ENV_DIR=${ENV_DIR:-/cluster/home/mpetro03/sokolovlab/conda_envs}   # where the env lives
ENV_PREFIX="$ENV_DIR/$ENV_NAME"
# keep conda's download cache next to the envs, not in the home folder
export CONDA_PKGS_DIRS=${CONDA_PKGS_DIRS:-$(dirname "$ENV_DIR")/conda_pkgs}
mkdir -p "$ENV_DIR" "$CONDA_PKGS_DIRS"

# --- conda: use the cluster module if there is one, otherwise install Miniforge in $HOME
if ! command -v conda >/dev/null 2>&1; then
  for m in miniforge anaconda/2023.07.tuftsai anaconda; do
    module load "$m" >/dev/null 2>&1 && break || true
  done
fi
if ! command -v conda >/dev/null 2>&1; then
  if [ ! -x "$HOME/miniforge3/bin/conda" ]; then
    echo "No conda module found: installing Miniforge into \$HOME/miniforge3"
    curl -fsSL -o /tmp/miniforge.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
    bash /tmp/miniforge.sh -b -p "$HOME/miniforge3"
  fi
  source "$HOME/miniforge3/etc/profile.d/conda.sh"
fi
eval "$(conda shell.bash hook)"

if [ ! -d "$ENV_PREFIX/conda-meta" ]; then
  CONDA_CMD=$(command -v mamba >/dev/null 2>&1 && echo mamba || echo conda)
  $CONDA_CMD env create -p "$ENV_PREFIX" -f environment.yml
fi
conda activate "$ENV_PREFIX"
echo "environment: $ENV_PREFIX"
python -c "import numpy, scipy, rdkit, netCDF4, networkx, pyscf, matplotlib; print('python packages OK')"

bash cluster/build_engines.sh
echo
echo "Setup done. Next: put the data in data/ (scripts/push_data.sh, run on your Mac), then"
echo "    bash cluster/submit.sh validation"
