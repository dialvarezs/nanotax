#!/usr/bin/env python3
"""
Assert that a directory is a conforming Assignment.

Four writers will eventually produce this shape, one per assigner, and they diverge first on
the boring things: whether an absent rank is a missing row or an empty cell, whether an
identifier was stringified, whether `unassigned` was emitted at zero. This is the one place
that says what the contract is, so every standardisation is checked against the same text.

The contract itself is docs/output-schema.md.
"""

import argparse
import csv
import json
import math
import sys
from pathlib import Path

UNASSIGNED = "unassigned"
TAXONOMY_COLUMNS = ["feature_id", "rank_index", "rank", "taxon_id", "taxon"]


def main():
    args = parse_arguments()
    problems = []

    identity = read_identity(args.assignment, problems)
    abundance, samples = read_abundance(args.assignment, problems)
    taxonomy = read_taxonomy(args.assignment, problems)
    coverage = read_coverage(args.assignment, problems)
    described = read_samples(args.assignment, problems)

    if identity is not None:
        ladder = identity.get("ladder") or []
        check_taxonomy_against_ladder(taxonomy, ladder, problems)
        check_coverage_against_ladder(coverage, ladder, problems)

    check_coverage_follows(abundance, taxonomy, coverage, samples, args.depths, identity, problems)
    check_features_agree(abundance, taxonomy, problems)
    check_samples_agree(samples, coverage, described, problems)
    check_columns_sum_to_depth(abundance, samples, args.depths, identity, problems)

    if problems:
        print(f"{args.assignment} does not conform:", file=sys.stderr)
        for problem in problems:
            print(f"  - {problem}", file=sys.stderr)
        raise SystemExit(1)

    print(f"{args.assignment} conforms: {len(abundance)} features over {len(samples)} samples")


# --------------------------------------------------------------------------------------
# The files
# --------------------------------------------------------------------------------------


def read_identity(directory, problems):
    path = directory / "assignment.json"
    if not path.exists():
        problems.append("assignment.json is missing")
        return None
    try:
        identity = json.loads(path.read_text())
    except json.JSONDecodeError as exc:
        problems.append(f"assignment.json is not valid JSON: {exc}")
        return None

    for field in ("assignment", "assigner", "marker", "gene", "scheme", "ladder", "pipeline_version"):
        if not identity.get(field):
            problems.append(f"assignment.json has no '{field}'")
    if not isinstance(identity.get("ladder"), list):
        problems.append("assignment.json's 'ladder' is not a list of rank names")
    if identity.get("assignment") and identity["assignment"] != directory.name:
        problems.append(
            f"assignment.json calls this '{identity['assignment']}' and it sits in "
            f"'{directory.name}'; the name is what it is published under"
        )
    if "reference" not in identity:
        problems.append("assignment.json does not embed the reference manifest")
    reference = identity.get("reference") or {}
    for field in ("scheme", "ladder"):
        if reference.get(field) and identity.get(field) and reference[field] != identity[field]:
            problems.append(
                f"assignment.json says its {field} is {identity[field]!r} and the reference it "
                f"embeds says {reference[field]!r}. Provenance cannot contradict the thing it "
                "describes."
            )
    for group, members in (identity.get("taxon_groups") or {}).items():
        if not group.startswith("grp:"):
            problems.append(f"assignment.json's taxon_groups is keyed by '{group}', not by a 'grp:' identifier")
        if not isinstance(members, list):
            problems.append(
                f"assignment.json maps '{group}' to {members!r}. A group maps to the taxa it "
                "stands for; the identifier the reference minted for it is internal to that "
                "reference and moves whenever it is rebuilt."
            )
    return identity


def read_abundance(directory, problems):
    rows, header = read_table(directory / "abundance.tsv", problems)
    if header is None:
        return {}, []

    if header[0] != "feature_id":
        problems.append(f"abundance.tsv's first column is '{header[0]}', not 'feature_id'")
    samples = header[1:]
    if not samples:
        problems.append("abundance.tsv has no sample columns")
    if samples != sorted(samples):
        problems.append("abundance.tsv's sample columns are not ordered by name")

    abundance = {}
    for number, row in enumerate(rows, start=2):
        feature = row["feature_id"]
        if feature in abundance:
            problems.append(f"abundance.tsv line {number}: '{feature}' appears twice")
        abundance[feature] = {}
        for sample in samples:
            value = parse_float(row[sample])
            if value is None:
                problems.append(
                    f"abundance.tsv line {number}: '{row[sample]}' under '{sample}' is not a number"
                )
            elif value < 0:
                problems.append(f"abundance.tsv line {number}: '{sample}' is negative")
            abundance[feature][sample] = value

    if UNASSIGNED not in abundance:
        problems.append(
            f"abundance.tsv has no '{UNASSIGNED}' row. A column sums to the reads that survived "
            "quality control, so it is present even when it is zero."
        )
    check_abundance_order(list(abundance), problems)
    return abundance, samples


def check_abundance_order(features, problems):
    """Sorted by feature_id, with unassigned last, so the file hashes the same way twice."""
    expected = sorted(f for f in features if f != UNASSIGNED)
    if UNASSIGNED in features:
        expected.append(UNASSIGNED)
    if features != expected:
        problems.append(
            "abundance.tsv is not sorted by feature_id with 'unassigned' last"
        )


def read_taxonomy(directory, problems):
    rows, header = read_table(directory / "taxonomy.tsv", problems)
    if header is None:
        return []
    if header != TAXONOMY_COLUMNS:
        problems.append(
            f"taxonomy.tsv's columns are {header}, not {TAXONOMY_COLUMNS}"
        )
        return []

    taxonomy = []
    for number, row in enumerate(rows, start=2):
        if row["feature_id"] == UNASSIGNED:
            problems.append(
                f"taxonomy.tsv line {number}: '{UNASSIGNED}' reached no taxon and has no lineage"
            )
        if not row["rank_index"].isdigit():
            problems.append(f"taxonomy.tsv line {number}: rank_index '{row['rank_index']}' is not an integer")
            continue
        for field in ("rank", "taxon_id", "taxon"):
            if not row[field].strip():
                problems.append(f"taxonomy.tsv line {number}: '{field}' is empty")
        if row["rank"] != row["rank"].lower():
            problems.append(f"taxonomy.tsv line {number}: rank '{row['rank']}' is not lowercase")
        taxonomy.append({**row, "rank_index": int(row["rank_index"])})

    check_taxonomy_order(taxonomy, problems)
    check_lineages_are_contiguous(taxonomy, problems)
    return taxonomy


def check_taxonomy_order(taxonomy, problems):
    ordered = sorted(taxonomy, key=lambda r: (r["feature_id"], r["rank_index"]))
    if taxonomy != ordered:
        problems.append("taxonomy.tsv is not sorted by feature_id, then rank_index")


def check_lineages_are_contiguous(taxonomy, problems):
    """
    A Feature names each rank at most once, and its rows climb.

    They are emphatically not required to be contiguous: real taxonomies have gaps, and NCBI
    has a great many — plenty of bacterial lineages carry a phylum and an order and no class
    at all. Demanding an unbroken ladder would reject the taxonomy rather than the data.
    """
    by_feature = {}
    for row in taxonomy:
        by_feature.setdefault(row["feature_id"], []).append(row["rank_index"])
    for feature, indices in by_feature.items():
        if len(set(indices)) != len(indices):
            problems.append(f"taxonomy.tsv: '{feature}' names a rank more than once")
        elif indices != sorted(indices):
            problems.append(f"taxonomy.tsv: '{feature}' has its ranks out of order")


def read_coverage(directory, problems):
    rows, header = read_table(directory / "coverage.tsv", problems)
    if header is None:
        return {"rows": [], "samples": []}
    if header[:2] != ["rank_index", "rank"]:
        problems.append(f"coverage.tsv's first columns are {header[:2]}, not ['rank_index', 'rank']")
        return {"rows": [], "samples": []}

    samples = header[2:]
    for number, row in enumerate(rows, start=2):
        for sample in samples:
            value = parse_float(row[sample])
            if value is None:
                problems.append(f"coverage.tsv line {number}: '{row[sample]}' under '{sample}' is not a number")
            elif not 0.0 <= value <= 1.0:
                problems.append(
                    f"coverage.tsv line {number}: '{sample}' is {value}; coverage is a share of "
                    "a sample's reads and lies between 0 and 1"
                )
    return {"rows": rows, "samples": samples}


def read_samples(directory, problems):
    rows, header = read_table(directory / "samples.tsv", problems)
    if header is None:
        return []
    if header[0] != "sample":
        problems.append(f"samples.tsv's first column is '{header[0]}', not 'sample'")
    if not rows:
        problems.append("samples.tsv has a header and no rows; every sample appears, with empty values if it has none")
    described = [row.get("sample", "") for row in rows]
    if described != sorted(described):
        problems.append("samples.tsv is not sorted by sample")
    return described


# --------------------------------------------------------------------------------------
# Between the files
# --------------------------------------------------------------------------------------


def check_taxonomy_against_ladder(taxonomy, ladder, problems):
    positions = {rank: index for index, rank in enumerate(ladder, start=1)}
    for row in taxonomy:
        if row["rank"] not in positions:
            problems.append(
                f"taxonomy.tsv: rank '{row['rank']}' is not on the ladder declared in "
                f"assignment.json ({', '.join(ladder)})"
            )
        elif positions[row["rank"]] != row["rank_index"]:
            problems.append(
                f"taxonomy.tsv: '{row['rank']}' is at rank_index {row['rank_index']}, but the "
                f"declared ladder puts it at {positions[row['rank']]}"
            )


def check_coverage_against_ladder(coverage, ladder, problems):
    """
    Every rank of the ladder gets a row, including the ones nothing reached: a rank missing
    from the table would be indistinguishable from a rank the scheme does not have.
    """
    reported = [(int(r["rank_index"]), r["rank"]) for r in coverage["rows"] if r["rank_index"].isdigit()]
    expected = list(enumerate(ladder, start=1))
    if reported != expected:
        problems.append(
            f"coverage.tsv reports {[r for _, r in reported]}, and the declared ladder is {ladder}"
        )


def check_features_agree(abundance, taxonomy, problems):
    counted = set(abundance) - {UNASSIGNED}
    # unassigned appearing here at all is reported where the lineage is read; leaving it in
    # would say a second, wrong thing about it
    described = {row["feature_id"] for row in taxonomy} - {UNASSIGNED}
    for feature in sorted(counted - described):
        problems.append(f"'{feature}' is in abundance.tsv with no lineage in taxonomy.tsv")
    for feature in sorted(described - counted):
        problems.append(f"'{feature}' has a lineage in taxonomy.tsv but no row in abundance.tsv")


def check_coverage_follows(abundance, taxonomy, coverage, samples, depths_path, identity, problems):
    """
    Coverage is not an independent statement: it is what abundance and taxonomy already say,
    divided by the sample's depth. Recomputing it here is the only way a wrong one is caught,
    and it has been wrong before — credited to a prefix of the ladder rather than to the ranks
    each Feature actually names.
    """
    if identity is None or not coverage["rows"]:
        return
    depths = read_depths_for(depths_path, identity.get("marker"))
    if not depths:
        return
    by_feature = {}
    for row in taxonomy:
        by_feature.setdefault(row["feature_id"], set()).add(row["rank"])
    for row in coverage["rows"]:
        for sample in samples:
            if sample not in depths or not depths[sample]:
                continue
            reached = sum(
                counts.get(sample) or 0.0
                for feature, counts in abundance.items()
                if row["rank"] in by_feature.get(feature, ())
            )
            expected = reached / depths[sample]
            reported = parse_float(row[sample])
            if reported is None or abs(reported - expected) > 1e-4:
                problems.append(
                    f"coverage.tsv says {reported} of '{sample}' reaches {row['rank']}, and "
                    f"abundance.tsv with taxonomy.tsv say {expected:.6f}"
                )


def read_depths_for(path, marker):
    # The reads the assigner was given, not the reads that survived quality control. The two
    # differ whenever a draw was taken to bound compute, and this check reading the wrong one
    # is what let four fifths of a subsampled run be published as unassigned.
    if not path or not path.exists():
        return {}
    depths = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["marker"] == marker and row["kept"] == "yes":
                depths[row["sample"]] = float(row["analysed"])
    return depths


def check_columns_sum_to_depth(abundance, samples, depths_path, identity, problems):
    """
    The invariant the whole table rests on: a sample's column sums to the reads that survived
    quality control, not to the reads that were assigned. Without it, proportions taken from
    two assignments of one sample mean different things.
    """
    if not depths_path or not depths_path.exists() or identity is None:
        return
    depths = read_depths_for(depths_path, identity.get("marker"))
    lost = set(depths) - set(samples)
    if lost:
        problems.append(f"abundance.tsv is missing {sorted(lost)}, which quality control kept")
    for sample in samples:
        if sample not in depths:
            problems.append(f"abundance.tsv holds '{sample}', which quality control did not keep")
            continue
        total = sum(counts.get(sample) or 0.0 for counts in abundance.values())
        if abs(total - depths[sample]) > 0.05:
            problems.append(
                f"'{sample}' sums to {total:.1f} and {depths[sample]:.0f} reads survived quality "
                "control. Every read is either assigned to a feature or in 'unassigned'."
            )


def check_samples_agree(samples, coverage, described, problems):
    if not coverage["samples"]:
        problems.append("coverage.tsv has no sample columns")
    elif coverage["samples"] != samples:
        problems.append(
            f"coverage.tsv covers {coverage['samples']} and abundance.tsv holds {samples}"
        )
    if described and described != sorted(samples):
        problems.append(
            f"samples.tsv describes {described} and abundance.tsv holds {sorted(samples)}"
        )


# --------------------------------------------------------------------------------------


def read_table(path, problems):
    if not path.exists():
        problems.append(f"{path.name} is missing")
        return [], None
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            problems.append(f"{path.name} is empty; it needs at least a header")
            return [], None
        return list(reader), list(reader.fieldnames)


def parse_float(text):
    try:
        value = float(text)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(value) or math.isinf(value) else value


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assignment", type=Path, help="Directory holding one Assignment")
    parser.add_argument("--depths", type=Path, help="qc/depth.tsv, to check what a column sums to")
    return parser.parse_args()


if __name__ == "__main__":
    main()
