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
    counts, lineages = {}, {}

    for path in args.reports:
        sample = sample_of(path)
        if sample not in depths:
            raise SystemExit(
                f"{path} is for '{sample}', which quality control did not report a depth for"
            )
        for feature, reads, lineage in read_report(path):
            counts.setdefault(feature, {})[sample] = reads
            lineages.setdefault(feature, lineage_rows(lineage, args.ladder))

    write_assignment(
        args.outdir,
        counts,
        lineages,
        sorted(depths),
        depths,
        identity_of(args, {}, args.manifest),
        args.metadata,
    )


def read_report(path):
    """
    EMU's report, one row per taxon plus its two rows for what it could not place. Those are
    left out: everything not attributed to a taxon is the unassigned row, and the tables are
    written from the sample's depth so that it is counted exactly once.
    """
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["tax_id"] in NOT_PLACED:
                continue
            if "estimated counts" not in row:
                raise SystemExit(
                    f"{path} has no 'estimated counts' column. EMU reports relative abundance "
                    "unless it is run with --keep-counts, and an Abundance Table holds reads."
                )
            yield row["tax_id"], float(row["estimated counts"]), row["lineage"]


def lineage_rows(lineage, ladder):
    """
    EMU writes the lineage as names alone, and gives an identifier only to the entry itself,
    so a rank is identified by the path down to it. That is what the reference offers, and it
    keeps two same-named genera under different families apart — which a bare name would not.

    Trailing empty fields are how EMU says the entry stops short of the finest rank.
    """
    names = [field.strip() for field in lineage.split(";")]
    rows = []
    for index, name in enumerate(names):
        if index >= len(ladder) or not name:
            break
        rows.append(
            {
                "rank_index": index + 1,
                "rank": ladder[index],
                "taxon_id": ";".join(names[: index + 1]),
                "taxon": binomial(names, index, ladder),
            }
        )
    return rows


def binomial(names, index, ladder):
    """
    EMU's species field is the epithet on its own — `amygdali`, not `Pseudomonas amygdali` —
    which means nothing without the genus above it, so the two are put back together.
    """
    name = names[index]
    if ladder[index] != "species" or "genus" not in ladder:
        return name
    genus = names[ladder.index("genus")] if ladder.index("genus") < len(names) else ""
    return f"{genus} {name}".strip() if genus and not name.startswith(genus) else name


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reports", type=Path, nargs="+", required=True, help="EMU abundance reports")
    parser.add_argument("--depths", type=Path, required=True, help="qc/depth.tsv")
    parser.add_argument("--metadata", type=Path, help="Sample metadata sheet")
    parser.add_argument("--manifest", type=Path, help="The reference's manifest")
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
