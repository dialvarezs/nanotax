#!/usr/bin/env python3
"""
Draw an Assignment's composition at every rank, one figure per rank and factor.

Bars cover all of a sample's reads: the most abundant taxa, the other taxa, and in grey the
reads that did not reach the rank.
"""

import argparse
import json
import re
from pathlib import Path

import matplotlib
import numpy as np
import polars as pl

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402

# Under colour blindness, neighbouring hues stay distinct from each other and all of them from the greys.
# Past the last one they repeat, hatched
HUES = ["#8cc7f9", "#e8a687", "#a89beb", "#84a85d", "#f3c875", "#c67eb5", "#a0e3a6", "#c97f59"]
OTHER_COLOUR = "#e3e3e3"
UNASSIGNED_COLOUR = "#333333"
TOP = 15

type Band = tuple[tuple[str, str, str | None], np.ndarray]


def main() -> None:
    args = parse_arguments()
    args.outdir.mkdir(parents=True, exist_ok=True)

    ladder = json.loads((args.assignment / "assignment.json").read_text())["ladder"]
    samples = pl.read_csv(args.assignment / "samples.tsv", separator="\t", infer_schema=False)
    residuals = pl.read_csv(args.projections / "residual.tsv", separator="\t")

    for index, rank in enumerate(ladder, start=1):
        taxa = pl.read_csv(
            args.projections / f"{index}_{rank}.tsv",
            separator="\t",
            schema_overrides={"taxon_id": pl.String, "taxon": pl.String},
        )
        bands = stack(taxa, residuals.filter(pl.col("rank") == rank), ladder, samples["sample"].to_list())
        for factor in args.factors or [None]:
            name = f"{args.assignment.name}_{index}_{rank}" + (
                f"_by_{re.sub(r'[^\w-]+', '_', factor)}" if factor else ""
            )
            draw(bands, samples, factor, f"{args.assignment.name}: {rank}", args.outdir / f"{name}.pdf")


def stack(taxa: pl.DataFrame, residual: pl.DataFrame, ladder: list[str], samples: list[str]) -> list[Band]:
    """One row per band, bottom first, as (label, colour, hatch) and the share of each sample's reads."""
    # NCBI reuses names across kingdoms, so a repeated one carries its identifier
    labelled = (
        pl.when(pl.col("taxon").is_duplicated())
        .then(pl.format("{} ({})", "taxon", "taxon_id"))
        .otherwise("taxon")
    )
    taxa = taxa.with_columns(label=labelled).sort(
        pl.sum_horizontal(samples), descending=True, maintain_order=True
    )
    counts = taxa.select(samples).to_numpy()

    bands: list[Band] = [
        ((label, HUES[i % len(HUES)], "////" if i >= len(HUES) else None), row)
        for i, (label, row) in enumerate(zip(taxa["label"][:TOP], counts))
    ]
    if len(taxa) > TOP:
        bands.append(((f"{len(taxa) - TOP} other taxa", OTHER_COLOUR, None), counts[TOP:].sum(axis=0)))

    # Finer ranks first, so the grey darkens as less is known
    stopped = dict(zip(residual["resolved_rank"], residual.select(samples).to_numpy()))
    steps = [step for step in reversed(ladder) if step in stopped]
    for i, step in enumerate(steps):
        bands.append(((f"only to {step}", str(0.75 - 0.4 * i / len(steps)), None), stopped[step]))
    if "unassigned" in stopped:
        bands.append((("unassigned", UNASSIGNED_COLOUR, None), stopped["unassigned"]))

    depths = sum(row for _, row in bands)
    return [(style, row / depths) for style, row in bands if row.any()]


def draw(bands: list[Band], samples: pl.DataFrame, factor: str | None, title: str, path: Path) -> None:
    ticks = samples["sample"].to_list()
    order = np.arange(len(ticks))
    if factor:
        order = samples[factor].arg_sort().to_numpy()
        ticks = [f"{ticks[i]}  [{samples[factor][int(i)] or 'no value'}]" for i in order]

    fig, axis = plt.subplots(figsize=(3 + 0.4 * max(len(order), 6), 5.5))
    bottom = np.zeros(len(order))
    for (label, colour, hatch), shares in bands:
        axis.bar(
            range(len(order)),
            shares[order],
            bottom=bottom,
            width=0.8,
            label=label,
            color=colour,
            hatch=hatch,
            edgecolor="white",
            linewidth=0.6,
        )
        bottom += shares[order]

    axis.set_ylim(0, 1)
    axis.set_xlim(-0.6, len(order) - 0.4)
    axis.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1))
    axis.set_ylabel("Share of reads")
    axis.set_xticks(range(len(order)), ticks, rotation=90)
    axis.set_title(f"{title}, by {factor}" if factor else title)
    axis.spines[["top", "right"]].set_visible(False)
    # Reversed, so the legend reads in the order of the stack
    axis.legend(reverse=True, bbox_to_anchor=(1.01, 1), loc="upper left", fontsize="small", frameon=False)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assignment", type=Path, help="Directory holding one Assignment")
    parser.add_argument("projections", type=Path, help="Directory written by project_ranks.py")
    parser.add_argument(
        "--factors", default=[], type=lambda s: s.split(","), help="Metadata columns to order by"
    )
    parser.add_argument("--outdir", type=Path, required=True)
    return parser.parse_args()


if __name__ == "__main__":
    main()
