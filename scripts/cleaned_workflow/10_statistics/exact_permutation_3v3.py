#!/usr/bin/env python3
"""Exact 3-vs-3 two-sided permutation test and Cliff's delta.

Use for six independent farm-level values. There are C(6,3)=20 assignments,
so the minimum attainable two-sided exact P-value is 0.10.
"""
from itertools import combinations
import argparse
import numpy as np

def cliffs_delta(a, b):
    gt = sum(x > y for x in a for y in b)
    lt = sum(x < y for x in a for y in b)
    return (gt - lt) / (len(a) * len(b))

def exact_test(a, b):
    values = np.array(list(a) + list(b), dtype=float)
    obs = abs(np.mean(a) - np.mean(b))
    n = len(values)
    k = len(a)
    diffs = []
    for idx_a in combinations(range(n), k):
        mask = np.zeros(n, dtype=bool)
        mask[list(idx_a)] = True
        x = values[mask]
        y = values[~mask]
        diffs.append(abs(x.mean() - y.mean()))
    p = sum(d >= obs - 1e-12 for d in diffs) / len(diffs)
    return obs, p, len(diffs)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--commercial", nargs=3, type=float, required=True)
    ap.add_argument("--free-range", nargs=3, type=float, required=True)
    args = ap.parse_args()
    obs, p, nperm = exact_test(args.commercial, args.free_range)
    print(f"Commercial_mean\t{np.mean(args.commercial):.6g}")
    print(f"Free_range_mean\t{np.mean(args.free_range):.6g}")
    print(f"Abs_mean_difference\t{obs:.6g}")
    print(f"Cliffs_delta_C_vs_FR\t{cliffs_delta(args.commercial,args.free_range):.6g}")
    print(f"Exact_two_sided_P\t{p:.6g}")
    print(f"Assignments\t{nperm}")
