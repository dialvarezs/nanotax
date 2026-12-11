#!/usr/bin/env python3
"""
Reduce an NCBI taxonomy dump to the taxa a Reference can actually assign, plus their
ancestors.

Standardisation has to write a lineage for every Feature, with an identifier at every rank,
and no assigner reports one: mmseqs will give the names of a lineage or the identifiers of
one, never the two aligned. So the Reference carries its own taxonomy — which is also what
makes an Assignment self-contained, since nothing downstream should need a taxonomy dump to
label a Feature.

The full dump is around 2.5 million nodes and 200 MB. The closure of a 16S database is tens
of thousands, so it travels with the Reference at no real cost.
"""

import argparse
import csv
from pathlib import Path


def main():
    args = parse_arguments()

    parents, ranks = read_nodes(args.taxdump / "nodes.dmp")
    merged = read_merged(args.taxdump / "merged.dmp")
    assigned = read_assigned(args.mapping, parents, merged)
    keep = closure(assigned, parents)
    # A retired identifier is carried as a rankless child of what it became, so a lineage
    # exists for it either way and walking up from it lands on the replacement's ranks.
    retired = {old: new for old, new in merged.items() if new in keep}
    names = read_names(args.taxdump / "names.dmp", keep)

    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["taxon_id", "parent_id", "rank", "taxon"])
        for taxid in sorted(keep):
            writer.writerow(
                [taxid, parents[taxid], ranks[taxid], names.get(taxid, f"taxon {taxid}")]
            )
        for old, new in sorted(retired.items()):
            writer.writerow([old, new, "no rank", names.get(new, f"taxon {new}")])

    print(f"{len(keep)} taxa reachable from {len(assigned)} the reference assigns, plus {len(retired)} retired identifiers")


def closure(taxids, parents):
    """Every taxon named by a sequence, and everything above it up to the root."""
    keep = set()
    for taxid in taxids:
        current = taxid
        while current not in keep:
            keep.add(current)
            following = parents.get(current, current)
            if following == current:
                break
            current = following
    return keep


def read_merged(path):
    """Retired identifiers and what they became. Consumers follow these, so we must too."""
    if not path.exists():
        return {}
    merged = {}
    with path.open() as handle:
        for line in handle:
            fields = [f.strip(" \t|\n") for f in line.split("\t|")]
            if len(fields) >= 2 and fields[0].isdigit() and fields[1].isdigit():
                merged[int(fields[0])] = int(fields[1])
    return merged


def read_assigned(mapping, parents, merged):
    """
    The accession-to-taxon mapping the reference was built from, following merges: a taxon
    retired since the mapping was written is reported by the assigner under its new
    identifier, and a lineage has to exist for that one.
    """
    assigned, unknown = set(), 0
    with mapping.open() as handle:
        for line in handle:
            fields = line.split()
            if len(fields) < 2 or not fields[1].isdigit():
                continue
            taxid = merged.get(int(fields[1]), int(fields[1]))
            if taxid in parents:
                assigned.add(taxid)
            else:
                unknown += 1
    if unknown:
        print(f"{unknown} sequences name a taxon the taxonomy does not have, and are skipped")
    return assigned


def read_nodes(path):
    parents, ranks = {}, {}
    with path.open() as handle:
        for line in handle:
            fields = line.split("\t|")
            taxid = int(fields[0])
            parents[taxid] = int(fields[1])
            ranks[taxid] = fields[2].strip()
    return parents, ranks


def read_names(path, keep):
    """Scientific names only; a taxon carries several names and just one of them is it."""
    names = {}
    with path.open() as handle:
        for line in handle:
            fields = line.split("\t|")
            if fields[3].strip() != "scientific name":
                continue
            taxid = int(fields[0])
            if taxid in keep:
                names[taxid] = fields[1].strip()
    return names


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--taxdump", type=Path, required=True, help="NCBI taxonomy dump directory")
    parser.add_argument("--mapping", type=Path, required=True, help="Accession to taxon identifier")
    parser.add_argument("--output", type=Path, required=True, help="Lineage table to write")
    return parser.parse_args()


if __name__ == "__main__":
    main()
