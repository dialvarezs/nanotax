#!/usr/bin/env python3
"""
Turn EMU's abundance report into a conforming Assignment.

EMU distributes a read's mass across taxa by expectation-maximisation rather than assigning
it to one, so its counts are fractional and no read has a single answer. It reports its own
identifiers with the lineage inline, at whatever rank the database entry sits — a genus
entry and a species entry are both ordinary rows — and it carries what it could not place
in two rows of its own.

Everything EMU does differently is absorbed here. The shape is written by
assignment_tables.py, which every assigner's standardisation ends in.
"""

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from assignment_tables import (  # noqa: E402
    identity_of,
    read_depths,
    sample_of,
    write_assignment,
)

# EMU's own words for the mass it did not attribute to a taxon it reports: reads that aligned
# to nothing, reads whose taxon the expectation-maximisation could not settle on, and reads
# under its abundance floor. The last stays at zero while the floor does, which is how the
# pipeline runs it — if it is ever not zero, someone has chosen a detection threshold, and
# these tables say so by counting that mass as unassigned rather than hiding it.
NOT_PLACED = {"unmapped", "mapped_unclassified", "mapped_filtered"}


def main():
    args = parse_arguments()

    depths = read_depths(args.depths, args.marker)
    native = read_native_ids(args.taxonomy, args.ladder)
    counts, lineages, described = {}, {}, {}

    for path in args.reports:
        sample = sample_of(path, "_rel-abundance.tsv")
        if sample not in depths:
            raise SystemExit(
                f"{path} is for '{sample}', which quality control did not report a depth for"
            )
        for feature, reads, lineage in read_report(path, args.ladder):
            if sample in counts.setdefault(feature, {}):
                raise SystemExit(
                    f"{path} reports '{feature}' more than once. EMU gives a taxon one row, so "
                    "two means the report is not what it claims to be."
                )
            counts[feature][sample] = reads
            if described.setdefault(feature, lineage) != lineage:
                raise SystemExit(
                    f"'{feature}' is reported as '{lineage}' in {path} and as "
                    f"'{described[feature]}' elsewhere. One identifier cannot be two taxa."
                )
            lineages.setdefault(feature, lineage_rows(lineage, args.ladder, native))

    # A sample with no report is not a sample of nothing: it would be published as entirely
    # unassigned, which reads as a result rather than as an absence.
    unreported = set(depths) - {sample_of(p, "_rel-abundance.tsv") for p in args.reports}
    if unreported:
        raise SystemExit(
            f"Quality control kept {', '.join(sorted(unreported))}, and EMU reported nothing "
            "for them. Every sample that survived has an answer, even if it is unassigned."
        )

    write_assignment(
        args.outdir,
        counts,
        lineages,
        sorted(depths),
        depths,
        identity_of(args, {}, args.manifest),
        args.metadata,
    )


def read_report(path, ladder):
    """
    EMU's report, one row per taxon plus its rows for what it could not place. Those are left
    out: everything not attributed to a taxon is the unassigned row, and the tables are
    written from the sample's depth so that it is counted exactly once.

    The report mirrors whatever shape its database's taxonomy had, and the databases do not
    agree: one carries a single `lineage` column, another a column per rank. Both are read
    here into the one shape the rest of this file works in.
    """
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        if "estimated counts" not in columns:
            raise SystemExit(
                f"{path} has no 'estimated counts' column. EMU reports relative abundance "
                "unless it is run with --keep-counts, and an Abundance Table holds reads."
            )
        shape = lineage_shape(columns, ladder, path)
        for row in reader:
            if row["tax_id"] in NOT_PLACED:
                continue
            yield row["tax_id"], float(row["estimated counts"]), ";".join(trim(shape(row)))


def lineage_rows(lineage, ladder, native):
    """
    EMU writes the lineage as names alone. Where the database has an entry for a prefix of
    it — and it has one for most, since entries sit at every rank — that entry's identifier
    is the rank's. Where it has none, the rank is identified by the path down to it, which
    is what the reference offers and which keeps two same-named genera under different
    families apart, as a bare name would not.

    Trailing empty fields are how EMU says the entry stops short of the finest rank. Empty
    fields *within* a lineage are a gap, not an end: real taxonomies have them, and skipping
    the rest would drop ranks the assigner did in fact resolve.
    """
    names = trim(field.strip() for field in lineage.split(";"))
    if len(names) > len(ladder):
        raise SystemExit(
            f"'{lineage}' has {len(names)} ranks and the declared ladder has {len(ladder)} "
            f"({', '.join(ladder)}). The reference and the catalog disagree about its shape."
        )

    rows = []
    for index, name in enumerate(names):
        if not name:
            continue
        path = ";".join(names[: index + 1])
        rows.append(
            {
                "rank_index": index + 1,
                "rank": ladder[index],
                "taxon_id": native.get(path, path),
                "taxon": binomial(names, index, ladder),
            }
        )
    return rows


def read_native_ids(taxonomy, ladder):
    """
    EMU's own identifier for every lineage its database describes. Entries sit at whatever
    rank the database has them, so a genus usually has one of its own and not only the
    species below it.
    """
    if not taxonomy or not taxonomy.exists():
        return {}
    native = {}
    with taxonomy.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        shape = lineage_shape(reader.fieldnames or [], ladder, taxonomy)
        for row in reader:
            path = trim(shape(row))
            if path:
                native.setdefault(";".join(path), row["tax_id"])
    return native


def lineage_shape(columns, ladder, where):
    """
    How to read a lineage out of a row. EMU mirrors its database's taxonomy, and the
    databases do not agree: one carries a single semicolon-separated `lineage`, another a
    column per rank — finest first, with ranks the ladder does not name. Reading by the
    ladder's own names settles the order either way.
    """
    if "lineage" in columns:
        return lambda row: [field.strip() for field in row["lineage"].split(";")]
    missing = [rank for rank in ladder if rank not in columns]
    if missing:
        raise SystemExit(
            f"{where} has neither a 'lineage' column nor one for {', '.join(missing)}. "
            f"It holds {', '.join(columns)}, and the declared ladder is {', '.join(ladder)}."
        )
    return lambda row: [(row[rank] or "").strip() for rank in ladder]


def trim(fields):
    """Trailing empty fields are how EMU says an entry stops short of the finest rank."""
    fields = list(fields)
    while fields and not fields[-1]:
        fields.pop()
    return fields


def binomial(names, index, ladder):
    """
    EMU's species field is the epithet on its own — `amygdali`, not `Pseudomonas amygdali` —
    which means nothing without the genus above it, so the two are put back together.
    """
    name = names[index]
    if ladder[index] != "species" or "genus" not in ladder:
        return name
    genus = names[ladder.index("genus")] if ladder.index("genus") < len(names) else ""
    if not genus or name == genus or name.startswith(f"{genus} "):
        return name
    return f"{genus} {name}"


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reports", type=Path, nargs="+", required=True, help="EMU abundance reports")
    parser.add_argument("--depths", type=Path, required=True, help="qc/depth.tsv")
    parser.add_argument("--metadata", type=Path, help="Sample metadata sheet")
    parser.add_argument("--manifest", type=Path, help="The reference's manifest")
    parser.add_argument("--taxonomy", type=Path, help="The database's taxonomy.tsv, for its own identifiers")
    parser.add_argument("--ladder", required=True, type=lambda s: s.split(","))
    parser.add_argument("--assignment", required=True)
    parser.add_argument("--marker", required=True)
    parser.add_argument("--gene", required=True)
    parser.add_argument("--scheme", required=True)
    parser.add_argument("--pipeline-version", dest="pipeline_version", default="unknown")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.set_defaults(assigner="emu")
    return parser.parse_args()


if __name__ == "__main__":
    main()
