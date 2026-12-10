#!/usr/bin/env python3
"""Compares the robustness run files of two campaigns or folders, point by point.

    compare-runs.py <A> <B> [--show 5]

A and B are campaign directories (one sub-directory per sweep with a run.json,
as written by submit-campaign.sh) or folders of run files (<sweep>.json).
Sweeps are matched by name. For every sweep present in both, the script
prints the number of points, the points whose correctness or truth table
differs, and the ratio of the summed simulation times (A/B). Exit status 1
if any truth table differs.
"""
import argparse
import json
import os
import sys


def runs(path):
    found = {}
    for entry in sorted(os.listdir(path)):
        full = os.path.join(path, entry)
        if os.path.isdir(full) and os.path.isfile(os.path.join(full, "run.json")):
            found[entry] = os.path.join(full, "run.json")
        elif entry.endswith(".json") and os.path.isfile(full):
            try:
                with open(full) as f:
                    if json.load(f).get("format") == "qcaforge-robustness-analysis":
                        found[entry[:-5]] = full
            except (ValueError, AttributeError):
                pass
    # campaign sweep directories carry a time stamp suffix only when submitted
    # one by one; strip "-YYYYMMDD-HHMMSS"
    return {name.rsplit("-", 2)[0] if name.count("-") >= 2 and name[-6:].isdigit() else name: f
            for name, f in found.items()}


def points(file):
    with open(file) as f:
        run = json.load(f)
    return {(p["ix"], p.get("iy")): p for p in run["points"]}


p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
p.add_argument("a")
p.add_argument("b")
p.add_argument("--show", type=int, default=5, help="differing points to list per sweep")
args = p.parse_args()
A, B = runs(args.a), runs(args.b)
print("sweep\tpoints\taccuracy_diff\ttruth_diff\ttime_ratio_a_over_b")
any_diff = False
for name in sorted(set(A) & set(B)):
    pa, pb = points(A[name]), points(B[name])
    common = sorted(set(pa) & set(pb), key=lambda k: (k[0], k[1] if k[1] is not None else -1))
    acc = [k for k in common if abs(pa[k]["accuracy"] - pb[k]["accuracy"]) > 1e-12]
    truth = [k for k in common if pa[k].get("truth_table") != pb[k].get("truth_table")]
    ta = sum(pa[k].get("duration_ms", 0) for k in common)
    tb = sum(pb[k].get("duration_ms", 0) for k in common)
    ratio = f"{ta / tb:.2f}" if tb else "-"
    print(f"{name}\t{len(common)}\t{len(acc)}\t{len(truth)}\t{ratio}")
    for k in truth[: args.show]:
        print(f"    x={pa[k]['x']} y={pa[k].get('y')}: accuracy {pa[k]['accuracy']:.4f} vs {pb[k]['accuracy']:.4f}")
    any_diff |= bool(truth)
only = sorted(set(A) ^ set(B))
if only:
    print("only in one of them:", ", ".join(only))
sys.exit(1 if any_diff else 0)
