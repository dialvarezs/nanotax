#!/usr/bin/env python3
"""
Turn MMseqs2 alignments into a conforming Assignment.

MMseqs2 reports every alignment that passes its filters, dozens per read, so the reads have
to be resolved to one taxon each before anything can be counted. A read is resolved to the
common ancestor of the taxa it hits within a margin of its best bitscore: taking every hit
puts most reads at family or above, and taking only the best pretends to a certainty
nanopore error rates do not support.

Everything the canonical schema requires is written here, and nothing about MMseqs2 leaves
this file. The schema is docs/output-schema.md; check_assignment.py enforces it.
"""

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

UNASSIGNED = "unassigned"


def main():
    args = parse_arguments()

    groups, members = read_groups(args.taxon_groups)
    taxonomy = Taxonomy(args.lineages, args.ladder, groups)
    depths = read_depths(args.depths, args.marker)

    counts = defaultdict(lambda: defaultdict(float))
    for path in args.hits:
        sample = path.name[: -len(".tsv")] if path.name.endswith(".tsv") else path.name
        if sample not in depths:
            raise SystemExit(f"{path} is for '{sample}', which quality control did not report a depth for")
        for candidates, reads in resolve(path, args.min_identity, args.bitscore_margin).items():
            counts[taxonomy.feature_of(candidates)][sample] += reads

    # Everything that reached a taxon. Reads that had alignments but resolved to nothing —
    # a taxon the reference does not describe, or an ancestor above the ladder — are as
    # unassigned as reads that had no alignment at all, so both are counted here once.
    samples = sorted(depths)
    for sample in samples:
        assigned = sum(counts[f][sample] for f in counts if f != UNASSIGNED)
        if assigned > depths[sample]:
            raise SystemExit(
                f"{sample} has {assigned:.0f} reads assigned out of {depths[sample]:.0f} that "
                "survived quality control. The alignments and the depth report disagree, which "
                "means they are not from the same run."
            )
        counts[UNASSIGNED][sample] = depths[sample] - assigned

    args.outdir.mkdir(parents=True, exist_ok=True)
    features = order_features(counts)
    write_abundance(args.outdir / "abundance.tsv", counts, features, samples)
    write_taxonomy(args.outdir / "taxonomy.tsv", taxonomy, features)
    write_coverage(args.outdir / "coverage.tsv", counts, taxonomy, features, samples, depths)
    write_samples(args.outdir / "samples.tsv", samples, args.metadata)
    write_identity(args.outdir / "assignment.json", args, members)


# --------------------------------------------------------------------------------------
# From alignments to one taxon per read
# --------------------------------------------------------------------------------------


def resolve(path, min_identity, margin):
    """Reads resolved to a taxon, counted. One pass, holding one read's hits at a time."""
    # Counted per distinct candidate set rather than per read, so the common ancestor is
    # computed a few hundred times instead of a few million.
    counts = defaultdict(float)
    for _read, hits in group_by_read(path, min_identity):
        best = max(bits for bits, _ in hits)
        counts[frozenset(taxid for bits, taxid in hits if bits >= (1.0 - margin) * best)] += 1.0
    return counts


def group_by_read(path, min_identity):
    """
    MMseqs2 writes a query's alignments together, so its hits can be gathered without
    holding the whole file — which for a deep sample is millions of rows.
    """
    current, hits, seen = None, [], set()
    with path.open() as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if len(row) < 6:
                continue
            read, identity, bits, taxid = row[0], float(row[2]), float(row[4]), int(row[5])
            if identity < min_identity * 100:
                continue
            if read != current:
                if hits:
                    yield current, hits
                if read in seen:
                    raise SystemExit(
                        f"{path} returns to read '{read}' after leaving it, so its alignments "
                        "are not contiguous and would be resolved as if they were two reads."
                    )
                seen.add(read)
                current, hits = read, []
            hits.append((bits, taxid))
    if hits:
        yield current, hits


# --------------------------------------------------------------------------------------
# The taxonomy the reference carries
# --------------------------------------------------------------------------------------


class Taxonomy:
    def __init__(self, path, ladder, groups):
        self.ladder = ladder
        self.groups = groups
        self.positions = {rank: index for index, rank in enumerate(ladder, start=1)}
        self.parents, self.ranks, self.names = {}, {}, {}
        with path.open() as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                taxid = int(row["taxon_id"])
                self.parents[taxid] = int(row["parent_id"])
                self.ranks[taxid] = row["rank"]
                self.names[taxid] = row["taxon"]
        self._lineages = {}
        self._resolved = {}

    def lineage(self, taxid):
        """From the root down to the taxon, itself included."""
        if taxid not in self._lineages:
            chain, seen = [], set()
            current = taxid
            while current in self.parents and current not in seen:
                chain.append(current)
                seen.add(current)
                if self.parents[current] == current:
                    break
                current = self.parents[current]
            self._lineages[taxid] = chain[::-1]
        return self._lineages[taxid]

    def common_ancestor(self, taxids):
        lineages = [self.lineage(t) for t in taxids if t in self.parents]
        if not lineages:
            return None
        shared = lineages[0]
        for lineage in lineages[1:]:
            length = 0
            while length < min(len(shared), len(lineage)) and shared[length] == lineage[length]:
                length += 1
            shared = shared[:length]
        return shared[-1] if shared else None

    def feature_of(self, candidates):
        """
        The Feature a read resolves to: its candidates' common ancestor, walked up to the
        finest rank the ladder names. A taxon merged into a Taxon Group is reported under
        the group's identifier rather than the synthetic one the reference gave it.
        """
        if candidates not in self._resolved:
            ancestor = self.common_ancestor(candidates)
            self._resolved[candidates] = self._nearest_named(ancestor)
        taxid = self._resolved[candidates]
        if taxid is None:
            return UNASSIGNED
        return self.groups.get(str(taxid), str(taxid))

    def _nearest_named(self, taxid):
        """
        NCBI is full of rankless nodes — and a Taxon Group leaves its members among them —
        so a taxon that reaches no rank the ladder names is reported at the nearest one
        above it, which is the coarser, true statement.
        """
        if taxid is None:
            return None
        for ancestor in reversed(self.lineage(taxid)):
            if self.ranks.get(ancestor) in self.positions:
                return ancestor
        return None

    def rows_for(self, feature):
        """One row per rank the feature reaches, from the top of the ladder down."""
        taxid = self._taxid_of(feature)
        if taxid is None:
            return []
        rows = []
        for ancestor in self.lineage(taxid):
            rank = self.ranks.get(ancestor)
            if rank in self.positions:
                name = self.groups.get(str(ancestor), self.names.get(ancestor, str(ancestor)))
                label = self.names.get(ancestor, str(ancestor))
                rows.append(
                    {
                        "rank_index": self.positions[rank],
                        "rank": rank,
                        "taxon_id": name if name.startswith("grp:") else str(ancestor),
                        "taxon": label,
                    }
                )
        return rows

    def _taxid_of(self, feature):
        if feature == UNASSIGNED:
            return None
        for synthetic, identifier in self.groups.items():
            if identifier == feature:
                return int(synthetic)
        return int(feature) if feature.isdigit() else None


# --------------------------------------------------------------------------------------
# The five files
# --------------------------------------------------------------------------------------


def order_features(counts):
    """Sorted, with unassigned last, so the same input writes the same bytes."""
    features = sorted(f for f in counts if f != UNASSIGNED)
    return features + [UNASSIGNED]


def write_abundance(path, counts, features, samples):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["feature_id"] + samples)
        for feature in features:
            writer.writerow([feature] + [f"{counts[feature].get(s, 0.0):.1f}" for s in samples])


def write_taxonomy(path, taxonomy, features):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["feature_id", "rank_index", "rank", "taxon_id", "taxon"])
        for feature in features:
            if feature == UNASSIGNED:
                continue
            for row in taxonomy.rows_for(feature):
                writer.writerow(
                    [feature, row["rank_index"], row["rank"], row["taxon_id"], row["taxon"]]
                )


def write_coverage(path, counts, taxonomy, features, samples, depths):
    """
    The share of a sample's post-quality-control reads that reaches each rank. Measured
    against reads rather than against assigned mass, which is what lets it fall below 100%
    at the coarsest rank and so reveal off-target amplification instead of hiding it.
    """
    # Credited to the ranks the feature actually names, not to the first N of the ladder:
    # real lineages have gaps, and NCBI has a great many — plenty of bacteria carry a phylum
    # and an order and no class at all.
    reached = {rank: defaultdict(float) for rank in taxonomy.ladder}
    for feature in features:
        if feature == UNASSIGNED:
            continue
        for row in taxonomy.rows_for(feature):
            for sample in samples:
                reached[row["rank"]][sample] += counts[feature].get(sample, 0.0)

    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["rank_index", "rank"] + samples)
        for index, rank in enumerate(taxonomy.ladder, start=1):
            shares = [
                f"{(reached[rank][s] / depths[s]) if depths[s] else 0.0:.6f}" for s in samples
            ]
            writer.writerow([index, rank] + shares)


def write_samples(path, samples, metadata_path):
    rows, columns = {}, []
    if metadata_path and metadata_path.exists():
        with metadata_path.open(newline="") as handle:
            reader = csv.DictReader(handle)
            columns = [c for c in (reader.fieldnames or []) if c != "sample"]
            rows = {row["sample"]: row for row in reader}
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample"] + columns)
        for sample in samples:
            described = rows.get(sample, {})
            writer.writerow([sample] + [described.get(c, "") for c in columns])


def write_identity(path, args, groups_by_member):
    identity = {
        "assignment": args.assignment,
        "assigner": "mmseqs2",
        "marker": args.marker,
        "gene": args.gene,
        "scheme": args.scheme,
        "ladder": args.ladder,
        "taxon_groups": groups_by_member,
        "pipeline_version": args.pipeline_version,
        "reference": json.loads(args.manifest.read_text()) if args.manifest else {},
    }
    path.write_text(json.dumps(identity, indent=2, sort_keys=True) + "\n")


# --------------------------------------------------------------------------------------


def read_depths(path, marker):
    """The reads that survived quality control, which is what a sample's column sums to."""
    depths = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["marker"] == marker and row["kept"] == "yes":
                depths[row["sample"]] = float(row["reads"])
    return depths


def read_groups(path):
    """Synthetic taxon identifier to the group identifier it stands for."""
    if not path or not path.exists():
        return {}, {}
    recorded = json.loads(path.read_text()).get("taxon_groups", {})
    # The synthetic identifier is an internal detail of the built reference — it moves
    # whenever the taxonomy is rebuilt — so what the assignment publishes is the membership.
    return (
        {synthetic: entry["id"] for synthetic, entry in recorded.items()},
        {entry["id"]: entry["members"] for entry in recorded.values()},
    )


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hits", type=Path, nargs="+", required=True, help="One <sample>.tsv per sample")
    parser.add_argument("--lineages", type=Path, required=True, help="The reference's taxonomy")
    parser.add_argument("--depths", type=Path, required=True, help="qc/depth.tsv")
    parser.add_argument("--metadata", type=Path, help="Sample metadata sheet")
    parser.add_argument("--manifest", type=Path, help="The reference's manifest")
    parser.add_argument("--taxon-groups", type=Path, dest="taxon_groups", help="Same manifest, read for its groups")
    parser.add_argument("--ladder", required=True, type=lambda s: s.split(","))
    parser.add_argument("--assignment", required=True)
    parser.add_argument("--marker", required=True)
    parser.add_argument("--gene", required=True)
    parser.add_argument("--scheme", required=True)
    parser.add_argument("--pipeline-version", dest="pipeline_version", default="unknown")
    parser.add_argument("--min-identity", dest="min_identity", type=float, default=0.85)
    parser.add_argument("--bitscore-margin", dest="bitscore_margin", type=float, default=0.01)
    parser.add_argument("--outdir", type=Path, required=True)
    return parser.parse_args()


if __name__ == "__main__":
    main()
