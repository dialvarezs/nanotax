#!/usr/bin/env python3
"""
Test whether coverage differs between the levels of each comparison factor.

If one group resolves worse than another at a rank, comparing them at that rank is confounded.
"""

import argparse
from pathlib import Path
from statistics import fmean

import polars as pl
from scipy.stats import kruskal, permutation_test


def main() -> None:
    args = parse_arguments()
    coverage = pl.read_csv(args.assignment / "coverage.tsv", separator="\t")
    samples = pl.read_csv(args.assignment / "samples.tsv", separator="\t", infer_schema=False)

    results = []
    for factor in args.factors:
        levels = samples.select("sample", level=factor).drop_nulls().group_by("level").agg("sample").sort("level")
        for shares in coverage.iter_rows(named=True):
            groups = {level: [shares[sample] for sample in members] for level, members in levels.iter_rows()}
            results.append({"factor": factor, "rank": shares["rank"], **compare(groups)})

    # Holm, over the ranks of one factor
    p = pl.col("p_value")
    holm = (p * (p.count() - p.rank("ordinal") + 1)).cum_max().clip(upper_bound=1)
    pl.DataFrame(results, schema_overrides={"p_value": pl.Float64}).with_columns(
        p_adjusted=holm.over("factor", order_by="p_value")
    ).write_csv(args.output, separator="\t", float_precision=4)


def compare(groups: dict[str, list[float]]) -> dict[str, int | str | float | None]:
    shares = [share for group in groups.values() for share in group]
    result: dict[str, int | str | float | None] = {
        "samples": len(shares),
        "mean_coverage": ";".join(f"{level}={fmean(group):.4f}" for level, group in groups.items()),
        "status": "tested",
        "p_value": None,
    }
    if len(groups) < 2:
        result["status"] = "fewer than two levels"
    elif min(map(len, groups.values())) < 2:
        result["status"] = "a level has one sample"
    elif len(set(shares)) == 1:
        result["status"] = "coverage is constant"
    else:
        # Permuted, because the chi-square approximation is unreliable with few samples per level
        result["p_value"] = permutation_test(
            list(groups.values()), lambda *values: kruskal(*values).statistic, alternative="greater", rng=1
        ).pvalue
    return result


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assignment", type=Path, help="Directory holding one Assignment")
    parser.add_argument("--factors", required=True, type=lambda s: s.split(","))
    parser.add_argument("--output", type=Path, required=True)
    return parser.parse_args()


if __name__ == "__main__":
    main()
