#!/usr/bin/env python3
"""Score one run of run_pipeline.py against a reference structure.

    python validation/validate.py RUN_DIR MOLECULE [--truth validation/truth.json]

Reads RUN_DIR/structures.json, writes RUN_DIR/validation.json and prints a short report.
Comparison levels, from loose to strict:
  framework  - ring skeleton only: atoms in rings, every element set to C, every bond single
  ring_atoms - ring skeleton with elements kept (finds hetero atoms in the rings)
  exact      - whole molecule, InChIKey connectivity layer (ignores tautomers and stereo)
For molecules without a reference (meteorites) it only lists the candidates.

Candidates for which the pipeline found no neutral closed-shell structure have smiles=null. For those the ring
skeleton is rebuilt from the search's own output (RUN_DIR/work/grow.out), so framework and ring_atoms can still
be judged; exact cannot.
"""
import argparse, json, os, sys
from collections import Counter

from rdkit import Chem, RDLogger
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

RDLogger.DisableLog("rdApp.*")


def mol(smi):
    if not smi:
        return None
    m = Chem.MolFromSmiles(smi)
    return m


def ring_part(m, keep_elements):
    """sub-molecule made only of ring atoms and ring bonds"""
    ri = m.GetRingInfo()
    keep = [a.GetIdx() for a in m.GetAtoms() if ri.NumAtomRings(a.GetIdx()) > 0]
    if not keep:
        return ""
    rw = Chem.RWMol()
    ix = {}
    for i in keep:
        a = m.GetAtomWithIdx(i)
        b = Chem.Atom(a.GetAtomicNum() if keep_elements else 6)
        b.SetNoImplicit(True)
        ix[i] = rw.AddAtom(b)
    for bd in m.GetBonds():
        i, j = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()
        if i in ix and j in ix and bd.IsInRing():
            rw.AddBond(ix[i], ix[j], Chem.BondType.SINGLE)
    q = rw.GetMol()
    q.UpdatePropertyCache(strict=False)
    return Chem.MolToSmiles(q)


GROUP_ATOMS = {"=O": ["O"], "OH": ["O"], "NH2": ["N"], "CH3": ["C"], "Cl": ["Cl"], "COOH": ["C", "O", "O"]}
RING_ELEMENT = {"N": 7, "NH": 7, "Nq": 7, "O": 8, "S": 16}


def skeleton_mol(s):
    """heavy-atom graph of a search skeleton (afmsolve.Mol), all bonds single"""
    rw = Chem.RWMol()
    for i in range(len(s.V)):
        a = Chem.Atom(RING_ELEMENT.get(s.G.get(i), 6)); a.SetNoImplicit(True); rw.AddAtom(a)
    for a, b in sorted(s.B):
        rw.AddBond(int(a), int(b), Chem.BondType.SINGLE)
    for i, g in s.G.items():
        el = GROUP_ATOMS.get(g)
        if not el:
            continue
        prev = int(i)
        for k, e in enumerate(el):
            x = Chem.Atom(e); x.SetNoImplicit(True); j = rw.AddAtom(x)
            rw.AddBond(prev if k < 2 else j - 2, j, Chem.BondType.SINGLE)
            if k == 0: prev = j
    m = rw.GetMol(); m.UpdatePropertyCache(strict=False); Chem.FastFindRings(m)
    return m


def search_skeletons(run_dir, code_dir, n):
    """the final skeletons in the order run_pipeline.py ranks them (same formula as there)"""
    f = os.path.join(run_dir, "work", "grow.out")
    if not os.path.exists(f):
        return None
    sys.path.insert(0, code_dir)
    import pickle
    import numpy as np
    import afmsolve  # noqa: F401  (class definitions for unpickling)
    F = pickle.load(open(f, "rb"))["final"]
    J = np.array([x[0] + .0025 * len(x[1].R) + .012 * len(x[1].G) for x in F])
    return [(float(x[0]), x[1]) for x in F]


def heavy(m):
    return Counter(a.GetSymbol() for a in m.GetAtoms() if a.GetAtomicNum() > 1)


def key(m):
    try:
        return Chem.MolToInchiKey(m).split("-")[0]
    except Exception:
        return None


def elements(m):
    m = Chem.AddHs(m)
    return Counter(a.GetSymbol() for a in m.GetAtoms())


def ring_sizes(m):
    return sorted(len(r) for r in m.GetRingInfo().AtomRings())


def compare(cand, ref):
    out = {}
    if ref is None or cand is None:
        return out
    out["framework"] = ring_part(cand, False) == ring_part(ref, False)
    out["ring_atoms"] = ring_part(cand, True) == ring_part(ref, True)
    out["exact"] = key(cand) == key(ref)
    ec, er = elements(cand), elements(ref)
    out["element_difference"] = {e: ec[e] - er[e] for e in sorted(set(ec) | set(er)) if ec[e] != er[e]}
    return out


def main():
    a = argparse.ArgumentParser()
    a.add_argument("run_dir")
    a.add_argument("molecule")
    here = os.path.dirname(os.path.abspath(__file__))
    a.add_argument("--truth", default=os.path.join(here, "truth.json"))
    a.add_argument("--code", default=os.path.join(here, "..", "code"))
    a.add_argument("--file", default="structures.json", help="e.g. structures_rescored.json")
    o = a.parse_args()

    sj = os.path.join(o.run_dir, o.file)
    if not os.path.exists(sj):
        sys.exit(f"no structures.json in {o.run_dir} (did the run finish?)")
    S = json.load(open(sj))
    cands = S["candidates"]
    T = json.load(open(o.truth)).get(o.molecule)

    ref = mol(T.get("smiles")) if T else None
    frame = mol(T.get("framework")) if T and T.get("framework") else ref
    rows = []
    sk = None
    if any(not c.get("smiles") for c in cands):
        try:
            sk = search_skeletons(o.run_dir, os.path.abspath(o.code), len(cands))
        except Exception as e:
            print("could not read work/grow.out:", repr(e)[:200])
    for n, c in enumerate(cands):
        m = mol(c.get("smiles"))
        r = dict(rank=c["rank"], misfit=c["misfit"], verdict=c["verdict"], smiles=c.get("smiles"),
                 formula=CalcMolFormula(m) if m else None, rings=c.get("rings"), groups=c.get("groups"),
                 valid_structure=m is not None)
        g = m
        hit = None
        if m is None and sk is not None:
            hit = next((x for x in sk if abs(x[0] - c["misfit"]) < 5e-5 and [len(q) for q in x[1].R] == c.get("rings")), None)
        if hit is not None:
            g = skeleton_mol(hit[1]); r["judged_from"] = "search skeleton (no closed-shell structure)"
            r["heavy_atoms"] = "".join(f"{e}{k}" for e, k in sorted(heavy(g).items()))
        if g is not None and frame is not None:
            r["framework"] = ring_part(g, False) == ring_part(frame, False)
            r["ring_atoms"] = ring_part(g, True) == ring_part(frame, True)
            if ref is not None:
                d = heavy(g); d.subtract(heavy(ref)); r["heavy_atom_difference"] = {e: v for e, v in d.items() if v}
        if m is not None and ref is not None:
            r.update({k: v for k, v in compare(m, ref).items() if k in ("exact", "element_difference")})
        rows.append(r)

    def first(k):
        return next((r["rank"] for r in rows if r.get(k)), None)

    top = rows[0] if rows else {}
    summary = dict(
        molecule=o.molecule,
        has_reference=T is not None and (ref is not None or frame is not None),
        reference_formula=CalcMolFormula(ref) if ref is not None else None,
        reference_ring_sizes=ring_sizes(frame) if frame is not None else None,
        n_candidates=len(rows),
        n_without_valid_structure=sum(not r["valid_structure"] for r in rows),
        top1_misfit=top.get("misfit"),
        top1_verdict=top.get("verdict"),
        top1_formula=top.get("formula"),
        top1_framework_correct=top.get("framework"),
        top1_ring_atoms_correct=top.get("ring_atoms"),
        top1_exact=top.get("exact"),
        first_rank_framework_correct=first("framework"),
        first_rank_ring_atoms_correct=first("ring_atoms"),
        first_rank_exact=first("exact"),
        baseline=T.get("baseline") if T else None,
        used_for_tuning=T.get("used_for_tuning") if T else None,
    )
    # an honest verdict says "not identified" when the framework is wrong
    if summary["top1_framework_correct"] is not None:
        conf = (top.get("verdict") or "").startswith("consistent")
        summary["verdict_honest"] = conf == bool(summary["top1_framework_correct"]) or not conf
    for k in ("gap_top1_top2", "heldout"):
        if k in S: summary[k] = S[k]
    if "side_groups" in S:
        sg = S["side_groups"]["sites"]; summary["side_sites_unresolved"] = f"{sum(x['unresolved'] for x in sg)} of {len(sg)}"
    name = "validation.json" if o.file == "structures.json" else "validation_" + o.file.replace("structures_", "")
    json.dump(dict(summary=summary, candidates=rows), open(os.path.join(o.run_dir, name), "w"), indent=1)

    print(f"== {o.molecule}: {len(rows)} candidates")
    for k, v in summary.items():
        if k not in ("molecule",):
            print(f"  {k:32s} {v}")
    print("  top candidates:")
    for r in rows[:5]:
        flags = " ".join(f"{k}={'Y' if r[k] else 'n'}" for k in ("framework", "ring_atoms", "exact") if k in r)
        what = r["formula"] or (f"no closed-shell structure; skeleton {r['heavy_atoms']}" if r.get("heavy_atoms") else "no valid structure")
        print(f"   #{r['rank']} misfit {r['misfit']:.4f}  {what}  {flags}  extra/missing heavy atoms {r.get('heavy_atom_difference', '-')}  {r['verdict']}")


if __name__ == "__main__":
    main()
