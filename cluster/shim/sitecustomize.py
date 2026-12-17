# Loaded automatically by Python when this folder is on PYTHONPATH (cluster/env.sh puts it there).
# The pipeline sizes its process pools with os.cpu_count(), which on a shared Slurm node returns every
# core of the machine, not the cores this job was given. That would start, say, 128 workers on 32 cores.
# This makes os.cpu_count() report the cores the job may actually use. The pipeline code is not changed.
import os

try:
    _n = len(os.sched_getaffinity(0))
except Exception:
    _n = None
_s = os.environ.get("SLURM_CPUS_PER_TASK")
if _s and _s.isdigit():
    _n = min(_n, int(_s)) if _n else int(_s)
if _n:
    os.cpu_count = lambda: _n
