#!/bin/bash -l
# Runs the unchanged pipeline on one molecule folder, then the validation.
#   bash cluster/run_molecule.sh MOLECULE [MINUTES]          (inside a Slurm job, or an interactive srun shell)
# Output: runs/<MOLECULE>_<jobid>/ with merged.npz, structures.json, validation.json, run_info.json, log.txt
set -euo pipefail
MOL=$1; MINUTES=${2:-${MINUTES:-45}}
REPO=${REPO:-$(cd "$(dirname "$0")/.." && pwd)}; export REPO
set +u; source "$REPO/cluster/env.sh"; set -u
TAG=${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-local}}${SLURM_ARRAY_TASK_ID:+_$SLURM_ARRAY_TASK_ID}
OUT="$REPO/runs/${MOL}_${TAG}"; mkdir -p "$OUT"
DATA="$REPO/data/$MOL"
[ -d "$DATA" ] || { echo "missing $DATA"; exit 1; }
EXTRA=""; [ -f "$DATA/EXCLUDE" ] && EXTRA="--exclude $(cat "$DATA/EXCLUDE")"   # optional list of scans to skip

echo "molecule $MOL | cores $NPROC | budget $MINUTES min | host $(hostname) | out $OUT"
T0=$(date +%s)
python "$REPO/code/run_pipeline.py" "$DATA" "$OUT" --minutes "$MINUTES" $EXTRA 2>&1 | tee "$OUT/log.txt"
T1=$(date +%s)

python - "$OUT" "$MOL" "$NPROC" "$MINUTES" "$T0" "$T1" <<'EOF'
import json, sys, platform, subprocess, numpy, scipy, rdkit
out, mol, n, mins, t0, t1 = sys.argv[1:]
try: commit = subprocess.check_output(["git", "-C", out + "/../..", "rev-parse", "--short", "HEAD"], text=True).strip()
except Exception: commit = None
json.dump(dict(molecule=mol, cpus=int(n), minutes=float(mins), wall_minutes=round((int(t1) - int(t0)) / 60, 1),
               host=platform.node(), git_commit=commit, python=platform.python_version(),
               numpy=numpy.__version__, scipy=scipy.__version__, rdkit=rdkit.__version__), open(out + "/run_info.json", "w"), indent=1)
EOF
python "$REPO/validation/validate.py" "$OUT" "$MOL" | tee "$OUT/validation.txt"
rm -rf "$OUT/work/fdbm"      # density cache, rebuilt on every run
