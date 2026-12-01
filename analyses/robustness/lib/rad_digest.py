#!/usr/bin/env python3
"""in-silico ddRAD digest of a single-sequence fasta
locus = fragment between adjacent cuts of different enzymes, within the size-selection window.
writes a 3-column BED (0-based, half-open) per enzyme pair and one summary row.
"""
import argparse
import csv
import re
import sys


def read_fasta(path):
    name, chunks = None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    sys.exit("expected a single-sequence fasta: " + path)
                name = line[1:].split()[0]
            else:
                chunks.append(line.strip().upper())
    return name, "".join(chunks)


def cut_positions(seq, site, cut):
    # lookahead so overlapping sites are all found; every site used is palindromic
    return [m.start() + cut for m in re.finditer("(?=%s)" % site, seq)]


def digest(seq, site1, cut1, site2, cut2, min_len, max_len):
    cuts = sorted([(p, 1) for p in cut_positions(seq, site1, cut1)]
                  + [(p, 2) for p in cut_positions(seq, site2, cut2)])
    loci = [(a, b) for (a, ea), (b, eb) in zip(cuts, cuts[1:])
            if ea != eb and min_len <= b - a <= max_len]
    n1 = sum(1 for _, e in cuts if e == 1)
    return n1, len(cuts) - n1, loci


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--enzymes", required=True, help="config/enzymes.tsv")
    ap.add_argument("--arm", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    chrom, seq = read_fasta(args.fasta)
    summary = open("%s/%s.rad_digest_summary.tsv" % (args.out_dir, args.arm), "w", newline="\n")
    summary.write("arm\tpair_id\tchrom\tchrom_len\tn_cut1\tn_cut2\tn_loci\tmean_locus_len\ttotal_bp\tfrac_chrom\n")
    for row in csv.DictReader(open(args.enzymes), delimiter="\t"):
        n1, n2, loci = digest(seq, row["site1"], int(row["cut1"]), row["site2"], int(row["cut2"]),
                              int(row["min_len"]), int(row["max_len"]))
        bed = open("%s/%s.%s.rad_loci.bed" % (args.out_dir, args.arm, row["pair_id"]), "w", newline="\n")
        for a, b in loci:
            bed.write("%s\t%d\t%d\n" % (chrom, a, b))
        bed.close()
        total = sum(b - a for a, b in loci)
        summary.write("%s\t%s\t%s\t%d\t%d\t%d\t%d\t%.1f\t%d\t%.6f\n" % (
            args.arm, row["pair_id"], chrom, len(seq), n1, n2, len(loci),
            total / len(loci) if loci else 0.0, total, total / len(seq)))
    summary.close()


if __name__ == "__main__":
    main()
