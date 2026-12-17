# hrafm-search

Molecular structures from merged constant-height CO-tip HR-AFM scans: the hackathon pipeline (challenge 1.4), packaged to run and validate on the Tufts HPC cluster.

**The code in `code/` is the submission code, unchanged.** `code_checksums.sha256` records the original files (`sha256sum -c code_checksums.sha256` from inside `code/`). Everything added lives outside `code/`: cluster scripts, a validation runner and a data-transfer script.

## What the pipeline does

```
scans (.nc) -> merge (lafmstack) -> ring growth with PPAFM (afmsolve) -> search with the density-based model (grow_job)
            -> side-group check (audit_job) -> structures.json (ranked, misfit, verdict, SMILES)
```

See `reference_results/SUBMISSION_README.md` for the method and the original results.

## Layout

| Path | What |
|---|---|
| `code/` | pipeline, unchanged (plus 4 helper scripts from `result_LAFM_refined/code`) |
| `environment.yml` | conda environment `hrafm`, created in `sokolovlab/conda_envs/` (Python 3.11, rdkit, pyscf, netCDF4, compilers) |
| `cluster/setup_env.sh` | one-time: creates the conda env from `environment.yml` + builds engines |
| `cluster/build_engines.sh` | builds `engines/PP.so` (ppafm 0.4.1 core, from PyPI source) and `engines/colever.so` |
| `config.sh` | cluster paths (env location, conda.sh) and the search budget |
| `jobs/hrafm_array.sh` | plain `sbatch` script: one array task per molecule |
| `cluster/submit.sh` | submits one Slurm job per molecule (job array) |
| `cluster/run_molecule.sh` | runs pipeline + validation for one molecule |
| `cluster/shim/sitecustomize.py` | makes `os.cpu_count()` return the cores Slurm gave the job (see below) |
| `validation/truth.json` | reference structures (TOAT, H2Pc, PTCDA; TOAT-Cl-2Br core only) |
| `validation/validate.py` | scores a run against its reference |
| `validation/collect.py` | one table of all runs -> `runs/summary.csv` |
| `scripts/push_data.sh` | run on your Mac: packs scans from the lab share and copies them to the cluster |
| `reference_results/` | results of the submission, for comparison |
| `data/`, `runs/`, `engines/` | not in git |

## Run it on the cluster

On your Mac (share mounted), from this repo:

```bash
scp hrafm-search.zip mpetro03@login.pax.tufts.edu:     # or: git clone your repo on the cluster
bash scripts/push_data.sh --send                        # scans -> ~/hrafm-search/data/ on the cluster
```

On the cluster:

```bash
ssh mpetro03@login.pax.tufts.edu
unzip hrafm-search.zip && cd hrafm-search               # skip if you cloned
bash cluster/setup_env.sh                               # once, ~10 min: env + engines
# env goes to /cluster/home/mpetro03/sokolovlab/conda_envs/hrafm (set ENV_DIR to change);
# conda's package cache to /cluster/home/mpetro03/sokolovlab/conda_pkgs
# by hand: conda env create -p /cluster/home/mpetro03/sokolovlab/conda_envs/hrafm -f environment.yml
#          conda activate /cluster/home/mpetro03/sokolovlab/conda_envs/hrafm && bash cluster/build_engines.sh
bash cluster/submit.sh validation                       # TOAT_exp, TOAT-Cl-2Br, H2Pc
bash cluster/submit.sh meteorites                       # meteorite0-2
squeue -u $USER
python validation/collect.py                            # after the jobs finish
```

Or with a plain sbatch script: `sbatch jobs/hrafm_array.sh` (validation set; `--export=ALL,SET=meteorites` or `SET=all` for the others). Cluster paths are in `config.sh`.

Settings for `submit.sh`, as environment variables: `CPUS` (16), `MEM` (32G), `TIME` (04:00:00), `MINUTES` (45, the search budget), `PARTITION` (batch; `preempt` starts sooner but can be killed). Example: `CPUS=16 MINUTES=90 bash cluster/submit.sh TOAT_exp`.

Each run writes `runs/<molecule>_<jobid>_<task>/`: `merged.npz`, `structures.json`, `validation.json`/`.txt`, `run_info.json` (cores, wall time, versions, git commit), `log.txt`, and `work/` (intermediate search files).

To skip bad scans for a molecule, put a comma-separated list of scan-name endings in `data/<molecule>/EXCLUDE` (passed to `--exclude`).

## Validation

`validate.py` compares each candidate with the reference at three levels:

- **framework**: ring skeleton only (all atoms as C, all bonds single). "Did it find the rings?"
- **ring_atoms**: ring skeleton with elements. "Did it put N/O in the right ring positions?"
- **exact**: whole molecule (InChIKey connectivity layer).

It also records whether the verdict was honest: a "consistent" verdict with a wrong framework is flagged.

Caveats on the references:

- **TOAT** was used to tune the thresholds and side-group calibration, so success on it is not independent evidence.
- **TOAT-Cl-2Br**: only the TOAT core is given; the search has no Br group, so it cannot get the exact structure.
- **H2Pc**: the scans hold two orientations, merged by hand in the submission; the automatic merge does not do this. The 16-membered inner ring cannot be grown by the search. Expect a poor result; it is still the only known molecule not used for tuning.
- **PTCDA**: one scan only; not in the default lists (run with `bash cluster/submit.sh PTCDA`).

Baseline from the submission (automatic runs): TOAT misfit 0.24 with the correct rings and three extra O groups; TOAT-Cl-2Br 0.43, wrong rings, reported "not identified".

## Smoke test (before the cluster)

The unchanged pipeline was run end to end on `TOAT_exp` with 2 cores and `--minutes 5` (25 min wall time):

- merge: 10 of 10 scans aligned, agreement 0.90-1.00
- top candidate misfit 0.258 (submission baseline 0.24 with a 45-min budget), verdict "consistent"
- correct six-ring framework and central N; one O too many (C21NO4 against C21NO3)
- **all six final candidates have `smiles: null`**: they carry OH where TOAT has C=O, which leaves no
  closed-shell structure. The final list therefore does *not* hold only complete-valence structures in an
  automatic run. `validate.py` judges such candidates from the search skeleton in `work/grow.out`.
- the side-group check (`work/audit.out`) prefers =O at site 13 over the H in the final structure; that
  result is not used by `run_pipeline.py`.

## Parallelism

- **Across molecules**: fully independent. `submit.sh` runs one Slurm array task per molecule, so all molecules run at the same time.
- **Within a molecule**: one node only. The pipeline uses Python `multiprocessing` (shared memory on one machine); it cannot spread one molecule over several nodes. Most steps score many candidates at once and scale with cores, but some steps refine only the best 8 candidates, so returns fall off beyond about 16-32 cores. `--minutes` fixes the search time, so more cores mean more candidates tried in that time, not a shorter run.
- The pipeline sizes its pools with `os.cpu_count()`, which on a shared node counts every core of the machine. `cluster/shim/sitecustomize.py` makes it report the cores Slurm allocated, without changing the code.
- No GPU is used.

## Data

The scans belong to the challenge organisers (Brookhaven, see `data/nc-sources.txt` after transfer) and are kept out of git. Do not push `data/` to a public repository.
