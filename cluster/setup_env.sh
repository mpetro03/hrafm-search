#!/bin/bash -l
# One-time setup. Same recipe as the CellViT env: a bare conda Python, everything else with pip.
# Run from the repo root (a tmux session on the login node is fine; nothing here is heavy):
#     tmux new -s hrafm            # reattach later: tmux attach -t hrafm
#     bash cluster/setup_env.sh
set -euo pipefail
cd "$(dirname "$0")/.."
source ./config.sh                                   # ENV_DIR, ENV_NAME, CONDA_SH
ENV_PREFIX="$ENV_DIR/$ENV_NAME"
set +u; source "$CONDA_SH"; set -u
mkdir -p "$ENV_DIR"

# 1. bare conda env with only Python (solves in seconds, even with the classic solver)
if [ ! -d "$ENV_PREFIX/conda-meta" ]; then
  conda create -y -p "$ENV_PREFIX" python=3.11
fi
set +u; conda activate "$ENV_PREFIX"; set -u

# 2. everything else from pip wheels
pip install --no-cache-dir -r requirements-env.txt
python -c "import numpy, scipy, rdkit, netCDF4, networkx, pyscf, matplotlib; print('python packages OK:', 'numpy', numpy.__version__, 'rdkit', rdkit.__version__, 'pyscf', pyscf.__version__)"
pip freeze > "$ENV_PREFIX/pip-freeze.txt"            # exact versions, for the record

# 3. the two simulation engines (system gcc; the default 7.3 has OpenMP)
bash cluster/build_engines.sh

echo
echo "environment: $ENV_PREFIX"
echo "Next: data into data/ (scripts/push_data.sh on your Mac), then  sbatch jobs/hrafm_array.sh"
