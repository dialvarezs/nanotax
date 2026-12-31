#!/usr/bin/env python3
"""
Alpha and beta diversity of an Assignment at every rank, and its rarefaction curves.

Only the taxa that reach a rank are counted. Coverage, the share of a sample's reads that they
hold, is given beside the indices: groups that differ in it are not comparable at that rank.
"""

import argparse
import json
import re
from pathlib import Path

import matplotlib
import numpy as np
import polars as pl
import polars.selectors as cs
from scipy.spatial.distance import cdist
from scipy.special import gammaln

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402

# Darker than the composition palette, because thin lines need more contrast
HUES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
STYLES = ["-", "--", ":", "-."]


def main() -> None:
    args = parse_arguments()
    for name in ("beta", "rarefaction"):
        (args.outdir / name).mkdir(parents=True, exist_ok=True)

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
        beta(counts).write_csv(
            args.outdir / "beta" / f"{index}_{rank}.tsv", separator="\t", float_precision=4
        )
        for factor in args.factors or [None]:
            name = f"{args.assignment.name}_{index}_{rank}"
            if factor:
                name += f"_by_{re.sub(r'[^\w-]+', '_', factor)}"
            title = f"{args.assignment.name}: {rank}"
            draw(counts, depth, metadata, factor, title, args.outdir / "rarefaction" / f"{name}.pdf")

    # From coverage, so a sample that did not reach a rank keeps its row, with empty indices
    table = coverage.unpivot(index=["rank_index", "rank"], variable_name="sample", value_name="coverage")
    table = table.join(pl.concat(indices), on=["rank", "sample"], how="left")
    table = table.join(metadata, on="sample", how="left", suffix="_metadata")
    table = table.sort("rank_index", "sample").drop("rank_index").with_columns(cs.float().round(4))
    table.write_csv(args.outdir / "alpha.tsv", separator="\t")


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


def draw(
    counts: pl.DataFrame, depth: float, metadata: pl.DataFrame, factor: str | None, title: str, path: Path
) -> None:
    """Rarefaction curves, one line per sample, coloured by the levels of the factor."""
    levels = metadata[factor].fill_null("no value").to_list() if factor else [""] * len(metadata)
    order = sorted(set(levels))

    fig, axis = plt.subplots(figsize=(7.5, 5))
    for sample, level in zip(metadata["sample"], levels):
        taxa = counts[sample].filter(counts[sample] > 0).to_numpy()
        if not len(taxa):
            continue
        depths = np.linspace(1, max(taxa.sum(), 1), 200)
        richness = expected_richness(taxa, depths)
        i = order.index(level)
        style = STYLES[i // len(HUES) % len(STYLES)]
        axis.plot(depths, richness, color=HUES[i % len(HUES)], linestyle=style, linewidth=1.6, label=level)
        axis.annotate(
            sample,
            (depths[-1], richness[-1]),
            xytext=(4, 0),
            textcoords="offset points",
            va="center",
            fontsize=7,
        )

    axis.axvline(depth, color="#8c8c8c", linestyle=":", linewidth=1)
    axis.set_xlim(left=0)
    axis.set_ylim(bottom=0)
    axis.set_xlabel("Reads that reach the rank")
    axis.set_ylabel("Expected taxa")
    axis.set_title(f"{title}, by {factor}" if factor else title)
    axis.spines[["top", "right"]].set_visible(False)
    if factor:
        lines = {line.get_label(): line for line in axis.lines[:-1]}
        shown = [level for level in order if level in lines]
        axis.legend(
            [lines[level] for level in shown],
            shown,
            title=factor,
            bbox_to_anchor=(1.06, 1),
            loc="upper left",
            fontsize="small",
            frameon=False,
        )
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assignment", type=Path, help="Directory holding one Assignment")
    parser.add_argument("projections", type=Path, help="Directory written by project_ranks.py")
    parser.add_argument(
        "--factors", default=[], type=lambda s: s.split(","), help="Metadata columns to colour by"
    )
    parser.add_argument("--outdir", type=Path, required=True)
    return parser.parse_args()


if __name__ == "__main__":
    main()
