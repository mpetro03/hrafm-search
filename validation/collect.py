#!/usr/bin/env python3
"""Gather every runs/*/validation.json into one table.

    python validation/collect.py [RUNS_DIR]      -> RUNS_DIR/summary.csv and a printed table
"""
import csv, glob, json, os, sys

runs = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "runs")
rows = []
for f in sorted(glob.glob(os.path.join(runs, "*", "validation.json"))):
    s = json.load(open(f))["summary"]
    meta = os.path.join(os.path.dirname(f), "run_info.json")
    info = json.load(open(meta)) if os.path.exists(meta) else {}
    b = s.get("baseline") or {}
    rows.append(dict(run=os.path.basename(os.path.dirname(f)), molecule=s["molecule"], cpus=info.get("cpus"),
                     minutes_budget=info.get("minutes"), wall_minutes=info.get("wall_minutes"),
                     top1_misfit=s["top1_misfit"], baseline_misfit=b.get("automatic_misfit"), top1_verdict=s["top1_verdict"],
                     top1_formula=s["top1_formula"], framework_ok=s.get("top1_framework_correct"),
                     ring_atoms_ok=s.get("top1_ring_atoms_correct"), exact=s.get("top1_exact"),
                     first_rank_framework=s.get("first_rank_framework_correct"), used_for_tuning=s.get("used_for_tuning")))
if not rows:
    sys.exit(f"no validation.json under {runs}")
out = os.path.join(runs, "summary.csv")
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
cols = ["run", "molecule", "cpus", "wall_minutes", "top1_misfit", "baseline_misfit", "framework_ok", "exact", "top1_verdict"]
print("  ".join(f"{c:>14s}" for c in cols))
for r in rows:
    print("  ".join(f"{str(r[c]):>14s}" for c in cols))
print("written", out)
