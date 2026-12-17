"""postprocess - turn the search output into the report: one cost for ranking, closed-shell check, side-group
summary from the audit, held-out height score, and labels that do not claim more than the numbers support.
Used by run_pipeline.py (new runs) and rescore.py (existing runs)."""
import numpy as np
from scipy import ndimage as ndi
import scoring

THRESHOLDS = (.33, .40)          # misfit limits from two known molecules (TOAT, TOAT-Cl-2Br): provisional
UNRESOLVED = .005                # side-group margin below which a site is called unresolved (provisional)
SOFTMAX_T = .015                 # scale of the relative weights; arbitrary, not a probability


def verdict(j, valid):
    v = "consistent with a correct structure" if j < THRESHOLDS[0] else "leading candidate, not identified" if j < THRESHOLDS[1] else "not identified"
    return v if valid else "not identified (no neutral closed-shell structure)"


def pick_holdout_height(M, hs):
    """the measured height farthest from the fit heights, preferring heights above them (less tip bending)"""
    z = np.asarray(M[2], float)
    cand = [h for h in z if min(abs(h - x) for x in hs) > 1e-6]
    if not cand:
        return None
    above = [h for h in cand if h > max(hs)]
    pool = above or cand
    return float(max(pool, key=lambda h: min(abs(h - x) for x in hs)))


def merge_window(M):
    z = np.unique(np.asarray(M[2], float))
    return max(.12, 1.1 * float(np.median(np.diff(z)))) if len(z) > 1 else .14


def side_groups(audit):
    """per edge site of the audited structure: its group, best group by the audit, runner-up and margin"""
    if not audit:
        return []
    rows = audit[0]["rows"]
    out = []
    for i in sorted({r[0] for r in rows}):
        R = sorted([(j, g) for k, g, j in rows if k == i])
        cur = audit[0]["truth"].get(i, "H")
        best, second = R[0], (R[1] if len(R) > 1 else (np.nan, None))
        out.append(dict(site=int(i), in_structure=cur, best=best[1], best_misfit=round(float(best[0]), 4),
                        runner_up=second[1], margin=round(float(second[0] - best[0]), 4),
                        unresolved=bool(second[0] - best[0] < UNRESOLVED),
                        disagrees_with_structure=bool(best[1] != cur and best[0] < dict((g, j) for j, g in R).get(cur, 9) - UNRESOLVED)))
    return out


def report(F, audit=None, hold=None, hold_info=None):
    """F: final list of (misfit, mol, params) as grow_job writes it. Returns the structures.json dict."""
    C = np.array([scoring.cost(f[0], f[1]) for f in F])
    order = np.argsort(C)
    P = np.exp(-(C - C.min()) / SOFTMAX_T); P /= P.sum()
    H = {}
    if hold:
        for r in hold["results"]:
            if "heldout" in r:
                H[r["index"]] = r
    cands = []
    for rank, i in enumerate(order):
        m = F[i][1]
        smi = scoring.lewis_smiles(m)
        c = dict(rank=rank + 1, misfit=round(float(F[i][0]), 4), cost=round(float(C[i]), 4),
                 closed_shell=smi is not None, verdict=verdict(F[i][0], smi is not None),
                 relative_weight=round(float(P[i]), 3), rings=[len(q) for q in m.R], groups=list(m.G.values()), smiles=smi)
        if i in H:
            c["heldout_misfit"] = round(H[i]["heldout"], 4)
            c["fitted_slices_misfit"] = round(H[i]["fitted"], 4)
        cands.append(c)
    if H:
        hr = sorted(range(len(cands)), key=lambda k: cands[k].get("heldout_misfit", 9))
        for n, k in enumerate(hr):
            cands[k]["rank_by_heldout"] = n + 1
    out = dict(candidates=cands)
    out["gap_top1_top2"] = round(float(C[order[1]] - C[order[0]]), 4) if len(order) > 1 else None
    if H:
        out["heldout"] = dict(hold_info or {}, top1_is_best_on_heldout=cands[0].get("rank_by_heldout") == 1)
    best_mol = F[order[0]][1]
    if audit:
        a = audit[0]
        same = len(a["V"]) == len(best_mol.V) and dict(a["truth"]) == dict(best_mol.G) and np.allclose(np.asarray(a["V"]), np.asarray(best_mol.V))
        out["side_groups"] = dict(audited_structure_is_rank1=bool(same), sites=side_groups(audit))
    out["notes"] = [
        "misfit: 0 = perfect. Thresholds %.2f/%.2f for the verdict come from two known molecules and are provisional." % THRESHOLDS,
        "relative_weight = exp(-(cost - best)/%.3f), normalised over this list: a ranking aid, not a probability." % SOFTMAX_T,
        "cost = misfit + penalties (rings %.4f, 5-rings %.4f, groups %.4f, no closed-shell structure %.3f)." % tuple(scoring.PEN[k] for k in ("ring", "five", "group", "invalid")),
        "heldout_misfit: same candidate and fitted tip, scored on a measured height left out of the fit. The merge averages "
        "neighbouring heights, so this height is only partly independent (see heldout.merge_window_A).",
        "side_groups: audit of the top structure; 'unresolved' when the best group beats the runner-up by < %.3f." % UNRESOLVED,
    ]
    return out
