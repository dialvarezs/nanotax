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
import pandas as pd

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402

# Neighbouring hues stay distinct under colour blindness; past the last one they repeat, hatched
HUES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
OTHER_COLOUR = "#e3e3e3"
UNASSIGNED_COLOUR = "#333333"
TOP = 15


def main():
    args = parse_arguments()
    args.outdir.mkdir(parents=True, exist_ok=True)

    ladder = json.loads((args.assignment / "assignment.json").read_text())["ladder"]
    samples = pd.read_csv(args.assignment / "samples.tsv", sep="\t", dtype=str, keep_default_na=False)
    samples = samples.set_index("sample")
    residuals = pd.read_csv(args.projections / "residual.tsv", sep="\t", index_col=["rank", "resolved_rank"])

    for rank in ladder:
        taxa = pd.read_csv(
            args.projections / f"{rank}.tsv", sep="\t", dtype={"taxon_id": str, "taxon": str}, keep_default_na=False
        )
        bands = stack(taxa, residuals.loc[rank], ladder)
        for factor in args.factors or [None]:
            name = f"{args.assignment.name}_{rank}" + (f"_by_{re.sub(r'[^\w-]+', '_', factor)}" if factor else "")
            draw(bands, samples, factor, f"{args.assignment.name}: {rank}", args.outdir / f"{name}.pdf")


def stack(taxa, residual, ladder):
    """One row per band, bottom first, as (label, colour, hatch) and the share of each sample's reads."""
    # NCBI reuses names across kingdoms, so a repeated one carries its identifier
    repeated = taxa["taxon"].duplicated(keep=False)
    labels = taxa["taxon"].where(~repeated, taxa["taxon"] + " (" + taxa["taxon_id"] + ")")
    taxa = taxa.drop(columns=["taxon_id", "taxon"]).set_index(labels)
    taxa = taxa.loc[taxa.sum(axis=1).sort_values(ascending=False, kind="stable").index]

    bands = [
        ((label, HUES[i % len(HUES)], "////" if i >= len(HUES) else None), row)
        for i, (label, row) in enumerate(taxa.head(TOP).iterrows())
    ]
    if len(taxa) > TOP:
        bands.append(((f"{len(taxa) - TOP} other taxa", OTHER_COLOUR, None), taxa.iloc[TOP:].sum()))

    # Finer ranks first, so the grey darkens as less is known
    stopped = [step for step in reversed(ladder) if step in residual.index]
    for i, step in enumerate(stopped):
        bands.append(((f"only to {step}", str(0.75 - 0.4 * i / len(stopped)), None), residual.loc[step]))
    if "unassigned" in residual.index:
        bands.append((("unassigned", UNASSIGNED_COLOUR, None), residual.loc["unassigned"]))

    depths = sum(row for _, row in bands)
    return [(style, row / depths) for style, row in bands if row.any()]


def draw(bands, samples, factor, title, path):
    order = samples.index if factor is None else samples.sort_values(factor, kind="stable").index
    ticks = order if factor is None else [f"{s}  [{samples.at[s, factor] or 'no value'}]" for s in order]

    fig, axis = plt.subplots(figsize=(3 + 0.4 * max(len(order), 6), 5.5))
    bottom = pd.Series(0.0, index=order)
    for (label, colour, hatch), shares in bands:
        shares = shares[order]
        axis.bar(
            range(len(order)), shares, bottom=bottom, width=0.8, label=label,
            color=colour, hatch=hatch, edgecolor="white", linewidth=0.6,
        )
        bottom += shares

    axis.set_ylim(0, 1)
    axis.set_xlim(-0.6, len(order) - 0.4)
    axis.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1))
    axis.set_ylabel("Share of reads")
    axis.set_xticks(range(len(order)), ticks, rotation=90)
    axis.set_title(title if factor is None else f"{title}, by {factor}")
    axis.spines[["top", "right"]].set_visible(False)
    # Reversed, so the legend reads in the order of the stack
    axis.legend(reverse=True, bbox_to_anchor=(1.01, 1), loc="upper left", fontsize="small", frameon=False)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assignment", type=Path, help="Directory holding one Assignment")
    parser.add_argument("projections", type=Path, help="Directory written by project_ranks.py")
    parser.add_argument("--factors", default=[], type=lambda s: s.split(","), help="Metadata columns to order by")
    parser.add_argument("--outdir", type=Path, required=True)
    return parser.parse_args()


if __name__ == "__main__":
    main()
