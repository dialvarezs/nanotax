#!/usr/bin/env python3
"""
Write the five files of an Assignment.

Every assigner's standardisation ends here, so that the thing four of them have in common —
the shape — is written once rather than four times. What each of them supplies is only what
it alone knows: how many reads each Feature carried, and what lineage the Feature has.

The schema is docs/output-schema.md and check_assignment.py enforces it.
"""

import csv
import json

UNASSIGNED = "unassigned"


def write_assignment(outdir, counts, lineages, samples, depths, identity, metadata_path=None, reported=None):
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


def _write_abundance(path, counts, features, samples):
    """Features down, samples across, which is the shape phyloseq, vegan and ANCOM-BC2 take."""
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["feature_id"] + samples)
        for feature in features:
            writer.writerow([feature] + [f"{counts[feature].get(s, 0.0):.1f}" for s in samples])


def _write_taxonomy(path, lineages, features):
    """One row per Feature per Rank, so its shape does not change with the Taxonomy Scheme."""
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["feature_id", "rank_index", "rank", "taxon_id", "taxon"])
        for feature in features:
            for row in lineages.get(feature, []):
                writer.writerow(
                    [feature, row["rank_index"], row["rank"], row["taxon_id"], row["taxon"]]
                )


def _write_coverage(path, counts, lineages, features, samples, depths, ladder):
    """
    The share of a Sample's post-quality-control reads reaching each Rank.

    Credited to the ranks a Feature actually names, not to a prefix of the ladder: real
    taxonomies have gaps, and NCBI has a great many. Measured against reads rather than
    against assigned mass, which is what lets it fall below 100% at the coarsest rank and so
    reveal off-target amplification instead of hiding it.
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
            shares = [
                f"{(reached[rank][s] / depths[s]) if depths[s] else 0.0:.6f}" for s in samples
            ]
            writer.writerow([index, rank] + shares)


def _write_samples(path, samples, metadata_path):
    """
    Whatever the metadata sheet carried, unchanged. A sample with no row still appears, with
    empty values: blanks and controls should not have to be given invented ones.
    """
    described, columns = {}, []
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


def read_depths(path, marker):
    """
    The reads the assigner was given, which is what a sample's column sums to.

    Not the reads that survived quality control, which is the column beside it: subsampling
    draws to bound compute, and counting what it left behind as reads that reached no taxon
    would put four fifths of a shallow run in the unassigned row.
    """
    depths = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["marker"] == marker and row["kept"] == "yes":
                depths[row["sample"]] = float(row["analysed"])
    return depths


def sample_of(path, suffix=".tsv"):
    """
    Standardisation is handed one file per sample, named for it. The suffix is the assigner's
    to state: a sample name may contain dots, and may end in anything a sheet allows.
    """
    name = path.name
    return name[: -len(suffix)] if name.endswith(suffix) else name


def identity_of(args, taxon_groups, manifest_path):
    """What the tables cannot state about themselves."""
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
