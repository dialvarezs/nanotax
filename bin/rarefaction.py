#!/usr/bin/env python3
"""
Rarefaction curves of an Assignment at every rank: the taxa expected at each depth.

The dotted line marks the depth at which diversity_indices.py gives the rarefied richness.
"""

import argparse
import json
import re
from pathlib import Path

import matplotlib
import numpy as np
import polars as pl
from diversity_indices import expected_richness

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402

# Darker than the composition palette, because thin lines need more contrast
HUES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
STYLES = ["-", "--", ":", "-."]


def main() -> None:
    args = parse_arguments()
    ladder = json.loads((args.assignment / "assignment.json").read_text())["ladder"]
    metadata = pl.read_csv(args.assignment / "samples.tsv", separator="\t", infer_schema=False)
    samples = metadata["sample"].to_list()

    for index, rank in enumerate(ladder, start=1):
        counts = pl.read_csv(
            args.projections / f"{index}_{rank}.tsv",
            separator="\t",
            columns=samples,
            schema_overrides=dict.fromkeys(samples, pl.Float64),
        )
        depth = min((total for total in counts.sum().row(0) if total), default=0)
        for factor in args.factors or [None]:
            name = f"{args.assignment.name}_{index}_{rank}"
            if factor:
                name += f"_by_{re.sub(r'[^\w-]+', '_', factor)}"
            draw(counts, depth, metadata, factor, f"{args.assignment.name}: {rank}", Path(f"{name}.pdf"))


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
    parser.add_argument("projections", type=Path, help="Directory with one table per rank")
    parser.add_argument(
        "--factors", default=[], type=lambda s: s.split(","), help="Metadata columns to colour by"
    )
    return parser.parse_args()


if __name__ == "__main__":
    main()
