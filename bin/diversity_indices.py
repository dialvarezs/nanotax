#!/usr/bin/env python3
"""
Alpha and beta diversity of an Assignment at every rank.

Only the taxa that reach a rank are counted. Coverage, the share of a sample's reads that they
hold, is given beside the indices: groups that differ in it are not comparable at that rank.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import polars as pl
import polars.selectors as cs
from scipy.spatial.distance import cdist
from scipy.special import gammaln


def main() -> None:
    args = parse_arguments()

    ladder = json.loads((args.assignment / "assignment.json").read_text())["ladder"]
    metadata = pl.read_csv(args.assignment / "samples.tsv", separator="\t", infer_schema=False)
    coverage = pl.read_csv(args.assignment / "coverage.tsv", separator="\t")
    samples = metadata["sample"].to_list()

    indices = []
    for index, rank in enumerate(ladder, start=1):
        counts = pl.read_csv(
            args.projections / f"{index}_{rank}.tsv",
            separator="\t",
            columns=samples,
            schema_overrides=dict.fromkeys(samples, pl.Float64),
        )
        # The samples are compared at the depth of the shallowest one that reaches the rank
        depth = min((total for total in counts.sum().row(0) if total), default=0)

        indices.append(alpha(counts, depth).with_columns(rank=pl.lit(rank)))
        beta(counts).write_csv(f"{index}_{rank}.tsv", separator="\t", float_precision=4)

    # From coverage, so a sample that did not reach a rank keeps its row, with empty indices
    table = coverage.unpivot(index=["rank_index", "rank"], variable_name="sample", value_name="coverage")
    table = table.join(pl.concat(indices), on=["rank", "sample"], how="left")
    table = table.join(metadata, on="sample", how="left", suffix="_metadata")
    table = table.sort("rank_index", "sample").drop("rank_index").with_columns(cs.float().round(4))
    table.write_csv("alpha.tsv", separator="\t")


def alpha(counts: pl.DataFrame, depth: float) -> pl.DataFrame:
    """Indices of each sample. Observed richness grows with depth, so the rarefied one is given too."""
    reads = pl.col("reads")
    # A single taxon would give -0.0
    shannon = reads.entropy(normalize=True).abs()
    return (
        counts.unpivot(variable_name="sample", value_name="reads")
        .filter(reads > 0)
        .group_by("sample")
        .agg(
            reads.sum(),
            observed=pl.len(),
            rarefied=reads.map_batches(
                lambda taxa: expected_richness(taxa.to_numpy(), np.array([depth]))[0],
                return_dtype=pl.Float64,
                returns_scalar=True,
            ),
            shannon=shannon,
            simpson=1 - ((reads / reads.sum()) ** 2).sum(),
            pielou=pl.when(pl.len() > 1).then(shannon / pl.len().log()),
        )
    )


def expected_richness(taxa: np.ndarray, depths: np.ndarray) -> np.ndarray:
    """Mean number of taxa in a random draw of each depth, without drawing (Hurlbert, 1971)."""
    total = taxa.sum()
    others = (total - taxa)[:, np.newaxis]
    left = np.maximum(others - depths, 0)
    missed = np.exp(
        gammaln(others + 1) - gammaln(left + 1) - gammaln(total + 1) + gammaln(total - depths + 1)
    )
    richness: np.ndarray = np.where(others >= depths, 1 - missed, 1).sum(axis=0)
    return richness


def beta(counts: pl.DataFrame) -> pl.DataFrame:
    """Bray-Curtis on shares, because on counts it would measure differences in depth."""
    shares = counts.select(pl.all() / pl.all().sum()).to_numpy().T
    distances = pl.DataFrame(cdist(shares, shares, "braycurtis"), schema=counts.columns).fill_nan(None)
    return distances.insert_column(0, pl.Series("sample", counts.columns))


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assignment", type=Path, help="Directory holding one Assignment")
    parser.add_argument("projections", type=Path, help="Directory with one table per rank")
    return parser.parse_args()


if __name__ == "__main__":
    main()
