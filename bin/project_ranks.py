#!/usr/bin/env python3
"""
Sum an Assignment's features at every rank of its ladder.

Each rank gets a table of the taxa that reach it. The reads that do not are counted in
residual.tsv, under the finest rank they did reach.
"""

import argparse
import json
from pathlib import Path

import polars as pl


def main() -> None:
    args = parse_arguments()
    args.outdir.mkdir(parents=True, exist_ok=True)

    ladder = json.loads((args.assignment / "assignment.json").read_text())["ladder"]
    text = {"feature_id": pl.String, "taxon_id": pl.String}
    counts = pl.read_csv(args.assignment / "abundance.tsv", separator="\t", schema_overrides=text)
    taxonomy = pl.read_csv(args.assignment / "taxonomy.tsv", separator="\t", schema_overrides=text)
    reads = pl.col(counts.columns[1:]).sum()
    finest = taxonomy.group_by("feature_id").agg(resolved_rank=pl.col("rank").sort_by("rank_index").last())
    stopped = counts.join(finest, on="feature_id", how="left").with_columns(
        pl.col("resolved_rank").fill_null("unassigned")
    )

    residuals = []
    for index, rank in enumerate(ladder, start=1):
        taxa = taxonomy.filter(pl.col("rank") == rank).select("feature_id", "taxon_id", "taxon")
        reached = counts.join(taxa, on="feature_id", validate="1:1")
        projected = reached.group_by("taxon_id", "taxon").agg(reads).sort("taxon_id")
        projected.write_csv(args.outdir / f"{index}_{rank}.tsv", separator="\t", float_precision=1)

        residual = stopped.join(taxa, on="feature_id", how="anti").group_by("resolved_rank").agg(reads)
        residuals.append(residual.sort("resolved_rank").insert_column(0, pl.lit(rank).alias("rank")))

    pl.concat(residuals).write_csv(args.outdir / "residual.tsv", separator="\t", float_precision=1)


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assignment", type=Path, help="Directory holding one Assignment")
    parser.add_argument("--outdir", type=Path, required=True)
    return parser.parse_args()


if __name__ == "__main__":
    main()
