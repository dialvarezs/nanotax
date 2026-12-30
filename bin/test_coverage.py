#!/usr/bin/env python3
"""
Test whether coverage differs between the levels of each comparison factor.

If one group resolves worse than another at a rank, comparing them at that rank is confounded.
"""

import argparse
from pathlib import Path

import pandas as pd
from scipy.stats import kruskal, permutation_test


def main():
    args = parse_arguments()
    coverage = pd.read_csv(args.assignment / "coverage.tsv", sep="\t", index_col="rank").drop(columns="rank_index")
    samples = pd.read_csv(args.assignment / "samples.tsv", sep="\t", dtype=str, keep_default_na=False)
    samples = samples.set_index("sample")

    results = []
    for factor in args.factors:
        tests = pd.DataFrame([compare(shares, samples[factor]) for _, shares in coverage.iterrows()])
        tests.insert(0, "factor", factor)
        tests.insert(1, "rank", coverage.index)
        # Holm, over the ranks of one factor
        ordered = tests["p_value"].astype(float).dropna().sort_values()
        tests["p_adjusted"] = (ordered * list(range(len(ordered), 0, -1))).cummax().clip(upper=1)
        results.append(tests)

    pd.concat(results).to_csv(args.output, sep="\t", index=False, float_format="%.4g")


def compare(shares, levels):
    levels = levels[levels != ""]
    groups = {level: group for level, group in shares[levels.index].groupby(levels)}
    result = {
        "samples": len(levels),
        "mean_coverage": ";".join(f"{level}={group.mean():.4f}" for level, group in groups.items()),
        "status": "tested",
        "p_value": None,
    }
    if len(groups) < 2:
        result["status"] = "fewer than two levels"
    elif min(len(group) for group in groups.values()) < 2:
        result["status"] = "a level has one sample"
    elif shares[levels.index].nunique() == 1:
        result["status"] = "coverage is constant"
    else:
        # Permuted, because the chi-square approximation is unreliable with few samples per level
        result["p_value"] = permutation_test(
            [group.to_numpy() for group in groups.values()],
            lambda *values: kruskal(*values).statistic,
            alternative="greater",
            rng=1,
        ).pvalue
    return result


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assignment", type=Path, help="Directory holding one Assignment")
    parser.add_argument("--factors", required=True, type=lambda s: s.split(","))
    parser.add_argument("--output", type=Path, required=True)
    return parser.parse_args()


if __name__ == "__main__":
    main()
