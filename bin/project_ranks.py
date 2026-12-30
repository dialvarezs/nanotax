#!/usr/bin/env python3
"""
Sum an Assignment's features at every rank of its ladder.

Each rank gets a table of the taxa that reach it. The reads that do not are counted in
residual.tsv, under the finest rank they did reach.
"""

import argparse
import json
from pathlib import Path

import pandas as pd


def main():
    args = parse_arguments()
    args.outdir.mkdir(parents=True, exist_ok=True)

    ladder = json.loads((args.assignment / "assignment.json").read_text())["ladder"]
    counts = pd.read_csv(args.assignment / "abundance.tsv", sep="\t", dtype={"feature_id": str})
    counts = counts.set_index("feature_id")
    # Without keep_default_na, a taxon called "NA" would be read as missing
    taxonomy = pd.read_csv(
        args.assignment / "taxonomy.tsv", sep="\t", dtype={"feature_id": str, "taxon_id": str}, keep_default_na=False
    )
    finest = taxonomy.sort_values("rank_index").groupby("feature_id")["rank"].last()
    finest = finest.reindex(counts.index, fill_value="unassigned").rename("resolved_rank")

    residuals = {}
    for rank in ladder:
        taxa = taxonomy[taxonomy["rank"] == rank].set_index("feature_id")[["taxon_id", "taxon"]]
        reached = taxa.join(counts, how="inner", validate="one_to_one")
        write(reached.groupby(["taxon_id", "taxon"]).sum(), args.outdir / f"{rank}.tsv")

        stopped = counts[~counts.index.isin(taxa.index)]
        residuals[rank] = stopped.groupby(finest[stopped.index]).sum()

    write(pd.concat(residuals, names=["rank"]), args.outdir / "residual.tsv")


def write(table, path):
    table.to_csv(path, sep="\t", float_format="%.1f")


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assignment", type=Path, help="Directory holding one Assignment")
    parser.add_argument("--outdir", type=Path, required=True)
    return parser.parse_args()


if __name__ == "__main__":
    main()
