# code_fixed: what changed against code/

Everything else is identical to `code/` (the submission code). Engines (`PP.so`, `colever.so`) are the same.

| # | Change | File | Changes the search? |
|---|---|---|---|
| 1 | **One cost for every ranking decision.** `scoring.cost()` is used by the search steps, the final list and the report. Before, the search used 0.003 per side group and the final ranking 0.012 per side group with no 5-ring term. Penalties can be set with `HRAFM_PEN_RING/FIVE/GROUP/INVALID`. | `scoring.py`, `grow_job.py`, `run_pipeline.py` | yes (final order) |
| 2 | **Valence check during the search (now OFF by default).** Skeletons with no neutral closed-shell structure can get a cost penalty (`HRAFM_PEN_INVALID`). With +0.03 it made TOAT worse (the search turned the central N into C to reach a closed-shell form), so the default is 0 and closed-shell status is only reported. Before, the check ran only when writing SMILES, and the final list could hold only impossible structures (all six for TOAT). | `scoring.py` | **yes** |
| 3 | **Six different structures in the final list**, not one structure in several poses. | `grow_job.py` | final list only |
| 4 | **Bug:** in the search without starting seeds, the refit of the starting candidates sat after a `break` and never ran. Not used by `run_pipeline.py` (it always passes seeds). | `grow_job.py` | only seedless runs |
| 5 | **Held-out height.** Every final candidate, with its fitted tip, is scored on one measured height that the fit did not use (the one farthest from the fit heights, preferring higher). Reported next to the fit; the ranking is not changed, but `rank_by_heldout` and `top1_is_best_on_heldout` show disagreements. The merge averages neighbouring heights, so the height is only partly independent; the report gives the distance and the merge window. | `holdout_job.py`, `run_pipeline.py` | no |
| 6 | **Side-group audit used.** The audit of the top structure is now in `structures.json`: per edge site the group in the structure, the best group, runner-up, margin, `unresolved` (margin < 0.005) and `disagrees_with_structure`. | `postprocess.py`, `run_pipeline.py` | no |
| 7 | **Honest labels.** `weight` becomes `relative_weight` (not a probability), `cost` and `closed_shell` are reported, `gap_top1_top2` is given, the thresholds are marked provisional, and a structure without a closed-shell form is never called "consistent". | `postprocess.py` | no |

`rescore.py` applies 1, 3, 5, 6 and 7 to a finished baseline run without a new search. Only 2 (and the search side of 1) needs a rerun.

Not changed (on purpose, for a clean comparison): search budget, group lists, priors, thresholds, the merge.

## Fixed-core mode (new)

`fixed_core.py` (driver) and `core_job.py`: the core is given as a SMILES; the blind ring search is skipped and the run
is spent on side groups. Steps: PPAFM pose fit of the core (both mirror images) -> skeleton (rings, ring hetero atoms,
central N kept) -> density-based fit of tip and pose -> every edge site x every group, each refitted -> groups that beat
the current one by more than `--margin` (0.005) are adopted -> refit -> repeat (`--rounds`, default 2).
Output `core_result.json`: per round and per site the current group, best group, runner-up, margin, `unresolved`, all
group misfits, site position in the image and the matching atom of the input SMILES; final structure, misfit, SMILES;
`core_final.xyz`. Job script: `run_core.sh`.

Tiny test here (TOAT core, 2 sites, groups H/=O/OH, 1 round, 1.7 min): the true C=O carbon got an O group (OH and =O
tied, flagged unresolved; H clearly worse), the true C-H site kept H.

## Br group (new)

`Br` is a side group (`afmsolve.atoms`: C–Br 1.89 Å; `lewis.py`; default group list of fixed-core mode). The force-field
tables already had Br; its free-atom density is computed once with PySCF and cached. Tiny test: Br at a TOAT C=O site
is rejected (misfit 0.517 vs 0.346 for H); bromochlorobenzene builds as `Clc1ccc(Br)cc1`.
