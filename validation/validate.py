#!/usr/bin/env python3
"""Score one run of run_pipeline.py against a reference structure.

    python validation/validate.py RUN_DIR MOLECULE [--truth validation/truth.json]

Reads RUN_DIR/structures.json, writes RUN_DIR/validation.json and prints a short report.
Comparison levels, from loose to strict:
  framework  - ring skeleton only: atoms in rings, every element set to C, every bond single
  ring_atoms - ring skeleton with elements kept (finds hetero atoms in the rings)
  exact      - whole molecule, InChIKey connectivity layer (ignores tautomers and stereo)
For molecules without a reference (meteorites) it only lists the candidates.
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
    a.add_argument("--truth", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "truth.json"))
    o = a.parse_args()

    sj = os.path.join(o.run_dir, "structures.json")
    if not os.path.exists(sj):
        sys.exit(f"no structures.json in {o.run_dir} (did the run finish?)")
    S = json.load(open(sj))
    cands = S["candidates"]
    T = json.load(open(o.truth)).get(o.molecule)

    ref = mol(T.get("smiles")) if T else None
    frame = mol(T.get("framework")) if T and T.get("framework") else ref
    rows = []
    for c in cands:
        m = mol(c.get("smiles"))
        r = dict(rank=c["rank"], misfit=c["misfit"], verdict=c["verdict"], smiles=c.get("smiles"),
                 formula=CalcMolFormula(m) if m else None, rings=c.get("rings"), groups=c.get("groups"),
                 valid_structure=m is not None)
        if m is not None and frame is not None:
            r["framework"] = ring_part(m, False) == ring_part(frame, False)
            r["ring_atoms"] = ring_part(m, True) == ring_part(frame, True)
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
    json.dump(dict(summary=summary, candidates=rows), open(os.path.join(o.run_dir, "validation.json"), "w"), indent=1)

    print(f"== {o.molecule}: {len(rows)} candidates")
    for k, v in summary.items():
        if k not in ("molecule",):
            print(f"  {k:32s} {v}")
    print("  top candidates:")
    for r in rows[:5]:
        flags = " ".join(f"{k}={'Y' if r[k] else 'n'}" for k in ("framework", "ring_atoms", "exact") if k in r)
        print(f"   #{r['rank']} misfit {r['misfit']:.4f}  {r['formula'] or '(no valid structure)'}  {flags}  {r['verdict']}")


if __name__ == "__main__":
    main()
