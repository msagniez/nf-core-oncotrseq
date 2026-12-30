#!/usr/bin/env python3
"""Fusions of Stellerator, one line per junction with the 5' gene first, in the format of the other fusion tools.

Made from the supporting reads (TSV of Stellerator) and not from its VCF, which:
  - has two calls for each junction, one per strand of the reads;
  - takes the end of the alignment as the breakpoint if both ends are clipped, even if the other gene is before it;
  - does not give the order of the genes.

For each read, the clipped bases of both alignments give their order in the read, thus the side of the breakpoint
that is kept for each gene. With the strand of the gene, it tells the 5' gene (kept before the breakpoint) from the
3' gene (kept after). This does not depend on the strand of the read. Both genes can't be ordered if they are both 5'
or both 3', or not in the annotation: 'oriented' is then 'no'.

base1, base2      most frequent breakpoint of the reads, 1-based. The reads within the tolerance of the list are
                  counted with it
junction1, 2      nearest exon boundary if it is within --max-shift bases, or the breakpoint
exon_boundaries   yes if this is the case for both genes
strand1, 2        strands of the genes. If not ordered: those that give the sides kept
"""
import argparse
import csv
import gzip
import re
from collections import Counter, defaultdict

COLUMNS = ["id", "gene1", "chrom1", "base1", "strand1", "junction1", "gene2", "chrom2", "base2", "strand2",
           "junction2", "reads", "oriented", "exon_boundaries"]
FAR = 10**9


def read_gtf(path):
    with open(path, "rb") as fh:
        zipped = fh.read(2) == b"\x1f\x8b"
    with (gzip.open if zipped else open)(path, "rt") as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if not line.startswith("#") and len(fields) > 8 and fields[2] == "exon":
                yield fields


def segment(start, strand, cigar):
    """Alignment: (first base in the read as sequenced, last base, first position, last position, strand)"""
    ops = [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar)]
    clip = lambda op: op[0] if op[1] in "SH" else 0
    before, after = clip(ops[0]), clip(ops[-1])
    aligned = sum(n for n, op in ops if op in "MI=X")
    first = before if strand == "+" else after
    return first, first + aligned, start, start + sum(n for n, op in ops if op in "MDN=X") - 1, strand


def breakpoints(a, b):
    """Position and side kept (L: before the position, R: after) of each alignment, and bases between them in the read"""
    def end(s, leaves):   # leaves: the read goes from this alignment to the other one
        return (s[3], "L") if leaves == (s[4] == "+") else (s[2], "R")
    a_first = a[:2] <= b[:2]
    gap = b[0] - a[1] if a_first else a[0] - b[1]
    return end(a, a_first), end(b, not a_first), abs(gap)


def tolerances(path):
    found = {}
    with open(path) as fh:
        for line in fh:
            fields = line.split("#")[0].split()
            if len(fields) > 2 and fields[2].isdigit():
                pair = tuple(sorted(gene.upper() for gene in fields[:2]))
                found[pair] = max(int(fields[2]), found.get(pair, 0))
    return found


def junctions(path):
    """One junction per read and pair of genes: the one between the alignments that follow each other in the read"""
    best = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            gene1, gene2 = row["query_gene"], row["matched_partner_gene"]
            if not gene2 or gene2 == "NA":
                continue
            a = segment(int(row["alignment_start"]), "-" if int(row["read_flags"]) & 16 else "+", row["cigar"])
            partner = [row["inferred_partner_reference"], row["inferred_partner_start"], row["inferred_partner_strand"]]
            for entry in filter(None, row["sa_tag"].split(";")):
                chrom, start, strand, cigar = entry.split(",")[:4]
                if [chrom, start, strand] != partner:
                    continue
                end1, end2, gap = breakpoints(a, segment(int(start), strand, cigar))
                ends = sorted([(gene1, row["reference_name"], *end1), (gene2, chrom, *end2)])
                key = row["read_name"], ends[0][0], ends[1][0]
                if key not in best or (gap, ends) < best[key]:
                    best[key] = gap, ends
    return [(read, ends) for (read, _, _), (_, ends) in best.items()]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tsv", required=True, help="supporting reads, output of Stellerator")
    parser.add_argument("--loci", required=True, help="list of fusions given to Stellerator, for the tolerances")
    parser.add_argument("--gtf", required=True, help="annotation of the same genome, .gz or not")
    parser.add_argument("--out", required=True)
    parser.add_argument("--max-shift", type=int, default=20)
    args = parser.parse_args()

    found = junctions(args.tsv)

    # Exons of the genes, by locus: some have several copies, such as DUX4L genes on the same chromosome
    names = {(end[1], end[0].upper()) for _, ends in found for end in ends}
    exons, strands, spans = defaultdict(set), defaultdict(Counter), {}
    for f in read_gtf(args.gtf) if names else []:
        name = re.search(r'(?:^|[ ;])gene_name "([^"]+)"', f[8])
        key = f[0], name.group(1).upper() if name else None
        if key in names:
            start, end = int(f[3]), int(f[4])
            exons[key].add((start, end))
            strands[key][f[6]] += 1
            low, high = spans.get(key, (start, end))
            spans[key] = min(low, start), max(high, end)

    def distance(end):
        low, high = spans.get((end[1], end[0].upper()), (-FAR, -FAR))
        return max(low - end[2], end[2] - high, 0)

    # The same junction can be given for several genes, if they overlap or are next to each other (such as those of the
    # immunoglobulins): only the nearest ones are kept
    nearest = {}
    for read, ends in found:
        key = read, tuple(sorted(end[1:] for end in ends))
        rank = sum(map(distance, ends)), ends
        if key not in nearest or rank < nearest[key]:
            nearest[key] = rank

    groups = defaultdict(list)
    for (read, _), (_, ends) in nearest.items():
        groups[tuple((gene, chrom, side) for gene, chrom, _, side in ends)].append((read, ends[0][2], ends[1][2]))

    slops, fusions = tolerances(args.loci), []
    for genes, reads in groups.items():
        slop = slops.get(tuple(sorted(gene[0].upper() for gene in genes)), 200)
        while reads:
            counts = Counter(read[1:] for read in reads)
            base = min(counts, key=lambda b: (-counts[b], b))
            near = lambda read: abs(read[1] - base[0]) <= slop and abs(read[2] - base[1]) <= slop
            fusions.append((len({read[0] for read in reads if near(read)}), genes, base))
            reads = [read for read in reads if not near(read)]

    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for i, (reads, genes, bases) in enumerate(sorted(fusions, key=lambda f: (-f[0], f[1:])), 1):
            ends = []
            for (gene, chrom, side), base in zip(genes, bases):
                key = chrom, gene.upper()
                strand = next(iter(strands[key])) if len(strands[key]) == 1 else None
                first = (side == "L") == (strand == "+") if strand in ("+", "-") else None
                # Ends of the exons kept before the breakpoint, starts of those kept after
                near = min((e[1] if side == "L" else e[0] for e in exons[key]),
                           key=lambda b: (abs(b - base), b), default=None)
                on_exon = near is not None and abs(near - base) <= args.max_shift
                ends.append(dict(gene=gene, chrom=chrom, base=base, side=side, first=first,
                                 junction=near if on_exon else base, on_exon=on_exon))
            oriented = {ends[0]["first"], ends[1]["first"]} == {True, False}
            if oriented and ends[1]["first"]:
                ends.reverse()
            row = {"id": f"STL{i:02d}", "reads": reads, "oriented": "yes" if oriented else "no",
                   "exon_boundaries": "yes" if all(e["on_exon"] for e in ends) else "no"}
            for n, end, forward in zip("12", ends, "LR"):
                row.update({k + n: end[k] for k in ("gene", "chrom", "base", "junction")})
                row["strand" + n] = "+" if end["side"] == forward else "-"
            out.write("\t".join(str(row[c]) for c in COLUMNS) + "\n")


if __name__ == "__main__":
    main()
