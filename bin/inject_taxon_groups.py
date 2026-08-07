#!/usr/bin/env python3
"""
Merge taxa a marker cannot physically separate into one node of an NCBI taxonomy dump.

The members are reparented under a synthetic node that takes over their rank, rather than
having their sequences remapped onto it. That keeps everything below them intact — a read
that unambiguously matches one species still resolves to that species — while making the
common ancestor of two members the group instead of the family above it. Every assigner
computes its own common ancestor, so doing this in the taxonomy is the one place that works
for all of them.
"""

import argparse
import csv
import json
import shutil
from pathlib import Path

NO_RANK = "no rank"


def main():
    args = parse_arguments()

    nodes = read_nodes(args.taxdump / "nodes.dmp")
    groups = read_groups(args.groups, args.gene, args.scheme)

    args.output.mkdir(parents=True, exist_ok=True)
    mapping = {}

    if groups:
        # Above every identifier the dump has ever used, not merely every live one: a
        # synthetic node reusing a merged or deleted taxid would be both at once.
        next_taxid = max_taxid(args.taxdump, nodes) + 1
        new_nodes = {}
        new_names = []
        for group in groups:
            taxid = next_taxid
            next_taxid += 1
            apply_group(group, taxid, nodes, new_nodes, new_names)
            # The members are recorded, not only the synthetic node: they survive as
            # assignable taxa, so whatever reads this has to be able to fold them.
            mapping[str(taxid)] = {
                "id": f"grp:{args.gene}/{args.scheme}/{group['name']}",
                "members": [str(m) for m in group["taxon_ids"]],
            }

        write_nodes(args.taxdump / "nodes.dmp", args.output / "nodes.dmp", nodes, new_nodes)
        write_names(args.taxdump / "names.dmp", args.output / "names.dmp", new_names)
        copied = {"nodes.dmp", "names.dmp"}
    else:
        copied = set()

    # Everything the taxonomy dump carries that we did not touch, above all merged.dmp and
    # delnodes.dmp, which the consumers read alongside the two files we rewrite.
    for path in args.taxdump.iterdir():
        if path.is_file() and path.name not in copied:
            shutil.copy(path, args.output / path.name)

    args.mapping.write_text(json.dumps(mapping, indent=2, sort_keys=True) + "\n")


def apply_group(group, taxid, nodes, new_nodes, new_names):
    """
    Insert one group: the synthetic node takes the members' rank and their common ancestor
    as its parent, and the members become rankless children of it.
    """
    members = group["taxon_ids"]

    missing = [m for m in members if m not in nodes]
    if missing:
        raise SystemExit(
            f"Taxon group '{group['name']}' names taxa absent from the taxonomy: "
            f"{', '.join(str(m) for m in missing)}"
        )

    ranks = {nodes[m]["rank"] for m in members}
    if len(ranks) > 1:
        raise SystemExit(
            f"Taxon group '{group['name']}' mixes ranks ({', '.join(sorted(ranks))}). "
            "A group stands in for its members at one rank, so they must share it."
        )
    rank = ranks.pop()

    # Members must be siblings. Anything else would hang the group off their common
    # ancestor and so delete every rank in between from their lineages: two genera in
    # different families would come out as a genus sitting directly under an order.
    parents = {nodes[m]["parent"] for m in members}
    if len(parents) > 1:
        raise SystemExit(
            f"Taxon group '{group['name']}' names taxa under {len(parents)} different "
            "parents. Merging them would drop the ranks between them and their common "
            "ancestor; only siblings can be grouped."
        )
    parent = parents.pop()
    if parent in members:
        raise SystemExit(
            f"Taxon group '{group['name']}' includes the parent of another of its members; "
            "grouping them would make the taxonomy cyclic."
        )

    # The group stands where its members stood, so it inherits the parent's division and
    # genetic code rather than inventing them.
    new_nodes[taxid] = dict(nodes[parent], parent=parent, rank=rank)
    new_names.append((taxid, group["name"]))
    for member in members:
        nodes[member] = {**nodes[member], "parent": taxid, "rank": NO_RANK}
    # Visible to any group applied after this one, which may name it as a parent
    nodes[taxid] = new_nodes[taxid]


def max_taxid(taxdump, nodes):
    """
    The largest identifier the dump uses anywhere, live or not. merged.dmp and delnodes.dmp
    keep retired identifiers meaningful, and consumers read them, so a synthetic node may
    not land on one.
    """
    largest = max(nodes)
    for name in ("merged.dmp", "delnodes.dmp"):
        path = taxdump / name
        if not path.exists():
            continue
        with path.open() as handle:
            for line in handle:
                fields = [f.strip(" \t|\n") for f in line.split("\t|")]
                largest = max(largest, *(int(f) for f in fields if f.isdigit()))
    return largest


def read_nodes(path):
    """
    Parent and rank are the only columns we reason about; the rest are carried so that a
    synthetic node can inherit its parent's division and genetic code rather than guess.
    """
    nodes = {}
    with path.open() as handle:
        for line in handle:
            fields = line.split("\t|")
            nodes[int(fields[0])] = {
                "parent": int(fields[1]),
                "rank": fields[2].strip(),
                "rest": fields[3:],
            }
    return nodes


def write_nodes(source, destination, nodes, new_nodes):
    """
    Rewritten field by field so that every column we do not understand survives untouched.
    """
    with source.open() as handle, destination.open("w") as out:
        for line in handle:
            fields = line.split("\t|")
            taxid = int(fields[0])
            node = nodes[taxid]
            fields[1] = f"\t{node['parent']}"
            fields[2] = f"\t{node['rank']}"
            out.write("\t|".join(fields))
        for taxid, node in sorted(new_nodes.items()):
            fields = [f"{taxid}", f"\t{node['parent']}", f"\t{node['rank']}"] + node["rest"]
            out.write("\t|".join(fields))


def write_names(source, destination, new_names):
    with source.open() as handle, destination.open("w") as out:
        shutil.copyfileobj(handle, out)
        for taxid, name in sorted(new_names):
            out.write(f"{taxid}\t|\t{name}\t|\t\t|\tscientific name\t|\n")


def read_groups(path, gene, scheme):
    with path.open() as handle:
        return [
            {"name": row["name"], "taxon_ids": [int(t) for t in row["taxon_ids"].split(";")]}
            for row in csv.DictReader(handle)
            if row["gene"] == gene and row["scheme"] == scheme
        ]


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--taxdump", type=Path, required=True, help="NCBI taxonomy dump directory")
    parser.add_argument("--groups", type=Path, required=True, help="Taxon group table")
    parser.add_argument("--gene", required=True, help="Gene the reference is built for")
    parser.add_argument("--scheme", required=True, help="Taxonomy scheme of the reference")
    parser.add_argument("--output", type=Path, required=True, help="Patched taxonomy dump")
    parser.add_argument("--mapping", type=Path, required=True, help="Synthetic taxid to group id")
    return parser.parse_args()


if __name__ == "__main__":
    main()
