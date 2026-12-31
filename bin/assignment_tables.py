#!/usr/bin/env python3
"""Write the five files of an Assignment, shared by every assigner."""

import argparse
import csv
import json
from collections.abc import Collection, Mapping
from pathlib import Path
from typing import Any, TypedDict

UNASSIGNED = "unassigned"

# {feature: {sample: reads}}
type Counts = Mapping[str, Mapping[str, float]]


class LineageRow(TypedDict):
    rank_index: int
    rank: str
    taxon_id: str
    taxon: str


type Lineages = Mapping[str, list[LineageRow]]


def write_assignment(
    outdir: Path,
    counts: Counts,
    lineages: Lineages,
    samples: list[str],
    depths: dict[str, float],
    identity: dict[str, Any],
    metadata_path: Path | None = None,
    reported: Collection[str] | None = None,
) -> None:
    """
    counts:   {feature: {sample: reads}}, without the unassigned row
    lineages: {feature: [{rank_index, rank, taxon_id, taxon}, ...]}, coarsest first
    depths:   {sample: reads the assigner was given}
    identity: the fields of assignment.json other than 'reference', which is embedded whole
    reported: samples the assigner wrote output for
    """
    # A sample with no output would otherwise be published as entirely unassigned
    missing = set(samples) - set(reported if reported is not None else samples)
    if missing:
        raise SystemExit(
            f"Quality control kept {', '.join(sorted(missing))}, and the assigner wrote nothing "
            "for them. Every sample that survived has an answer, even if it is unassigned."
        )
    counted = {f: {s: round(v, 1) for s, v in row.items()} for f, row in counts.items()}
    counted[UNASSIGNED] = {}
    for sample in samples:
        assigned = sum(counted[f].get(sample, 0.0) for f in counted if f != UNASSIGNED)
        if assigned - depths[sample] > 0.5:
            raise SystemExit(
                f"{sample} has {assigned:.0f} reads assigned out of {depths[sample]:.0f} that "
                "survived quality control. The assigner's output and the depth report disagree, "
                "which means they are not from the same run."
            )
        # Rounding can push the column past the depth; the largest feature absorbs the excess
        excess = round(assigned - depths[sample], 1)
        if excess > 0:
            top = max((f for f in counted if sample in counted[f]), key=lambda f: counted[f][sample])
            counted[top][sample] = round(counted[top][sample] - excess, 1)
        counted[UNASSIGNED][sample] = round(max(0.0, -excess), 1)

    outdir.mkdir(parents=True, exist_ok=True)
    features = sorted(f for f in counted if f != UNASSIGNED) + [UNASSIGNED]

    _write_abundance(outdir / "abundance.tsv", counted, features, samples)
    _write_taxonomy(outdir / "taxonomy.tsv", lineages, features)
    _write_coverage(outdir / "coverage.tsv", counted, lineages, features, samples, depths, identity["ladder"])
    _write_samples(outdir / "samples.tsv", samples, metadata_path)
    (outdir / "assignment.json").write_text(json.dumps(identity, indent=2, sort_keys=True) + "\n")


def _write_abundance(path: Path, counts: Counts, features: list[str], samples: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["feature_id"] + samples)
        for feature in features:
            writer.writerow([feature] + [f"{counts[feature].get(s, 0.0):.1f}" for s in samples])


def _write_taxonomy(path: Path, lineages: Lineages, features: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["feature_id", "rank_index", "rank", "taxon_id", "taxon"])
        for feature in features:
            for row in lineages.get(feature, []):
                writer.writerow([feature, row["rank_index"], row["rank"], row["taxon_id"], row["taxon"]])


def _write_coverage(
    path: Path,
    counts: Counts,
    lineages: Lineages,
    features: list[str],
    samples: list[str],
    depths: dict[str, float],
    ladder: list[str],
) -> None:
    """Share of each sample's reads reaching each rank.
    Against reads, not assigned mass, so off-target shows.
    """
    reached = {rank: {sample: 0.0 for sample in samples} for rank in ladder}
    for feature in features:
        if feature == UNASSIGNED:
            continue
        for row in lineages.get(feature, []):
            for sample in samples:
                reached[row["rank"]][sample] += counts[feature].get(sample, 0.0)

    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["rank_index", "rank"] + samples)
        for index, rank in enumerate(ladder, start=1):
            shares = [f"{(reached[rank][s] / depths[s]) if depths[s] else 0.0:.6f}" for s in samples]
            writer.writerow([index, rank] + shares)


def _write_samples(path: Path, samples: list[str], metadata_path: Path | None) -> None:
    """The metadata sheet unchanged; a sample with no row still appears, with empty values."""
    described: dict[str, dict[str, str]] = {}
    columns: list[str] = []
    if metadata_path and metadata_path.exists():
        with metadata_path.open(newline="") as handle:
            reader = csv.DictReader(handle)
            columns = [c for c in (reader.fieldnames or []) if c != "sample"]
            described = {row["sample"]: row for row in reader}
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample"] + columns)
        for sample in samples:
            row = described.get(sample, {})
            writer.writerow([sample] + [row.get(c, "") for c in columns])


def read_depths(path: Path, marker: str) -> dict[str, float]:
    """Reads the assigner was given (not those surviving QC, which subsampling reduces)."""
    depths = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["marker"] == marker and row["kept"] == "yes":
                depths[row["sample"]] = float(row["analysed"])
    return depths


def sample_of(path: Path, suffix: str = ".tsv") -> str:
    """Sample name from a per-sample file; the suffix is explicit because names may contain dots."""
    name = path.name
    return name[: -len(suffix)] if name.endswith(suffix) else name


def identity_of(
    args: argparse.Namespace, taxon_groups: dict[str, list[str]], manifest_path: Path | None
) -> dict[str, Any]:
    reference = json.loads(manifest_path.read_text()) if manifest_path else {}
    for field in ("scheme", "ladder"):
        if reference.get(field) and reference[field] != getattr(args, field):
            raise SystemExit(
                f"The reference's manifest records {field} {reference[field]!r} and the catalog "
                f"says {getattr(args, field)!r}. Provenance that contradicts itself is worse "
                "than none; the reference and the catalog have to be brought back into step."
            )
    return {
        "assignment": args.assignment,
        "assigner": args.assigner,
        "marker": args.marker,
        "gene": args.gene,
        "scheme": args.scheme,
        "ladder": args.ladder,
        "taxon_groups": taxon_groups,
        "pipeline_version": args.pipeline_version,
        "reference": reference,
    }
