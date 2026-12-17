# hrafm-search: molecular structures from multi-height CO-tip HR-AFM

Hackathon challenge **1.4 — Molecular Structure Determination by High-resolution Scanning Probe Microscopy**
(Eric Altman, Yale; Percy Zahl, BNL).

**Team:** Nishant Kumar (Tufts University), Ankit Bansal (Georgia Institute of Technology), Mikhail Petrov (Tufts University) · **Licence:** MIT (see `LICENSE`)

The workflow takes several constant-height CO-tip frequency-shift (Δf) scans of one molecule and returns ranked
candidate structures (atoms and connectivity) with a fit-quality verdict that is allowed to say *"not identified"*,
and, in **fixed-core mode**, a per-site table of side groups with margins and an *unresolved* flag, which is the part
of the problem the challenge singles out.

## Approach

```
GXSM .nc scans ─► merge (align, de-drift, reject tip jumps, local regression along height)
              ─► propose ring skeletons with fast PPAFM simulations (blind mode)  ── or ──  place a given core (fixed-core mode)
              ─► fit tip + pose with a density-based AFM model (FDBM physics) at 3 heights, in absolute Hz
              ─► edit rings / side groups, refit (blind)       ── or ──  test every group at every edge site, refit (fixed-core)
              ─► ranked structures, misfit, verdict, held-out-height score, side-group table, overlays
```

- **Merging** (`lafmstack.py`) borrows the alignment and up-sampling of localization AFM (Heath et al., Nature 2021);
  scans at different heights are combined by local polynomial regression along height rather than averaged.
- **Forward models**: the C++ core of [ppafm](https://github.com/Probe-Particle/ppafm) for fast screening, and our own
  implementation of the full-density-based model behind [DBSPM](https://github.com/SPMTH/DBSPM) (Ellner, Pou, Pérez)
  with free-atom densities and a CO lever (`fdbm.py`, `colever.c`). DBSPM itself is not run.
- **Misfit**: half absolute Δf, half 0.3–1.5 Å detail, over three heights; 0 = perfect.
- **Nothing is trained.** Per candidate, tip and pose parameters are fitted by Levenberg–Marquardt; hand-set priors and
  thresholds were tuned on the known molecules (see Limits).

## Code

| Folder | Content |
|---|---|
| `code/` | the pipeline as first submitted (unchanged; `code_checksums.sha256`) |
| `code_fixed/` | improvements: report fixes, held-out height score, side-group report, **fixed-core mode**, overlay plots (`code_fixed/CHANGES.md`) |
| `validation/` | reference structures (`truth.json`) and scoring against them (framework / ring atoms / exact) |
| `cluster/`, `jobs/`, `*.sh`, `config.sh` | Slurm scripts for the Tufts HPC cluster (`docs/CLUSTER.md`) |
| `reference_results/` | results and README of the first submission |
| `docs/figures/` | example overlays |

## Results (measured; 16 cores per molecule, 45-min search budget)

**Blind search, original code**, one run per molecule on the same settings:

| Molecule | #1 misfit | Verdict | Against the known structure |
|---|---|---|---|
| TOAT (known) | 0.247 | consistent | correct 6-ring framework and central N; 3 extra O groups; no closed-shell form |
| TOAT-Cl-2Br (known core) | 0.366 | leading candidate, not identified | wrong rings (10 vs 6) |
| H2Pc (known) | 0.738 | not identified | failed (scans hold two orientations; the 16-membered ring cannot be grown) |
| meteorite0 | 0.47–0.48 | not identified | no reference |
| meteorite1 | 0.496 | not identified | no reference |
| meteorite2 | 0.524 | not identified | no reference |

No wrong structure was called "consistent". The meteorite numbers of the first submission (e.g. 0.383 for meteorite0)
came from hand-guided runs with extra starting chains and are not reproduced by the automatic run.

**Fixed-core mode on TOAT** (core given as SMILES; 12 edge sites × 9 groups, 2 rounds, **4.7 min**): misfit 0.247.

| | Result |
|---|---|
| Substituent **positions** | all 3 true C=O sites found; 6 of 9 C–H sites correct with clear margins; 2 false groups, both flagged *unresolved*, and a third already preferring H |
| Substituent **identity** | NH2 chosen over C=O at all 3 true sites (margins 0.004–0.008) |

**Fixed-core mode on TOAT-Cl-2Br** (TOAT core given; Br group added; 12 sites × 10 groups, 2 rounds, 5.5 min): misfit 0.309
(blind search 0.366 with a wrong 10-ring core; true structure 0.32 per the first submission).

| | Result |
|---|---|
| Halogen **positions** | the three symmetric outer-ring positions stand out in two independent runs (up to 0.13 better than H) |
| Halogen **identity** | all three assigned Br (true: 1 Cl + 2 Br); Br beats CH3/Cl by 0.019–0.027 at two sites, 0.003 at the third; Cl vs Br not separable |
| O groups | O placed at 2 of 3 C=O sites; 3 extra C=O at C–H sites |

A misfit below the true structure's means the extra groups absorb model error (no electrostatics), so a lower misfit alone
does not mean a better structure.

![TOAT-Cl-2Br fixed core](docs/figures/core_TOAT-Cl-2Br_Br.png)

The identity error has a clear physical cause: the density-based model has **no electrostatics**, and C=O and NH2 differ
mainly in charge. That is the next fix (point charges on molecule and CO tip). The blind search avoids the error only
because NH2 is not in its group list.

![TOAT overlay](docs/figures/TOAT_blind_rank1_overlay.png)

*Measured Δf with the top blind-search structure drawn on it, its simulation and the residual, at the three fit heights
(local test run, 2 cores).*

## Lessons from changes we tried

- A valence (closed-shell) penalty **during** the search made TOAT worse: true TOAT needs three C=O together, every
  one-step edit toward it passes through a radical, and the search escaped by turning the central N into C. Closed-shell
  status is now reported, not penalized (default `HRAFM_PEN_INVALID=0`).
- The density-based simulation shifts by about 1.5 Hz between 0.3 and 0.2 Å grids. Candidates compare fairly at the
  fixed 0.3 Å grid, but fitted tip parameters are not physical numbers.

## Limits

- Known molecules: 4 (TOAT, TOAT-Cl-2Br core, H2Pc, PTCDA). TOAT and TOAT-Cl-2Br were used to tune priors and
  thresholds, so H2Pc is the only independent check, and it fails at merging. Verdict thresholds (0.33 / 0.40) are
  provisional; relative weights are a ranking aid, not probabilities.
- The search builds flat fused 5- and 6-rings (plus single-bonded benzene); no alkyl links or non-planar parts. The
  paper's proposal for meteorite1 (Frye-Jones et al., PSJ 2026, Fig. 10, molecule 1) has alkyl links.
- Tunneling-current maps are merged but not scored.

## Next steps

1. Electrostatics in the density-based model; rerun the TOAT fixed-core test as before/after.
2. Keep a side group only if it beats H also on a held-out height.
3. Fixed-core runs for meteorite1/2 from the paper's proposed cores; more groups (CHO, ester, ethyl, missing-H radical; Br added).
4. Confidence from stability: repeat the side-group test under tip, height and merge perturbations.
5. Later: a per-site side-group classifier trained on simulations, checked by the physics fit.

## Running

Setup (Linux; conda for Python only, the rest from pip wheels):

```bash
conda create -y -p $ENV python=3.11 && conda activate $ENV
pip install -r requirements-env.txt
pip download --no-deps --no-binary :all: ppafm==0.4.1 && tar xzf ppafm-0.4.1.tar.gz
g++ -fPIC -std=c++11 -O3 -fopenmp -shared ppafm-0.4.1/ppafm/cpp/ProbeParticle.cpp -o code/PP.so
gcc -O3 -ffast-math -fopenmp -shared -fPIC code/colever.c -o code/colever.so -lm
export AFM_LIBS=$PWD/code OMP_NUM_THREADS=1
```

Put the scans of one molecule (GXSM `*-Xp-McBSP-Freq.nc`, `*-M-Xp-Topo.nc`, `*-Xp-MixmIn-0mITunnel.nc`) in a folder, then:

```bash
python code/run_pipeline.py SCANS OUT --minutes 45                       # blind search, original
python code_fixed/run_pipeline.py SCANS OUT --minutes 45                  # blind search + report fixes
python code_fixed/fixed_core.py SCANS_OR_merged.npz OUT --core "SMILES"   # fixed-core side groups
python validation/validate.py OUT TOAT_exp                                # score against a known structure
python code_fixed/plot_overlay.py OUT                                     # overlay figure
```

Slurm examples: `run_fixed.sh`, `run_core.sh`, `plot_all.sh`, `jobs/hrafm_array.sh` (cluster paths in `config.sh`).
The pipeline parallelizes over processes on one node (`multiprocessing`); molecules run as independent array tasks; no GPU.

## Data

The measurements belong to the challenge organisers (BNL) and are not included. Meteorite molecules and imaging
conditions: Frye-Jones et al., *Planet. Sci. J.* 7, 213 (2026), doi:10.3847/PSJ/ae9a8d.

## References

- G. R. Heath et al., Localization atomic force microscopy, *Nature* 594, 385 (2021)
- ppafm: https://github.com/Probe-Particle/ppafm
- M. Ellner, P. Pou, R. Pérez, *ACS Nano* 13, 786 (2019); DBSPM: https://github.com/SPMTH/DBSPM
- J. W. Frye-Jones et al., *Planet. Sci. J.* 7, 213 (2026)
