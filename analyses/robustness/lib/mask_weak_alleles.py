#!/usr/bin/env python3
"""mask weakly supported extra alleles at multiallelic sites (vcf text, stdin -> stdout)
genotypes of unsupported carriers (or all carriers of a failed allele) set to missing; sites never dropped.
"""
import argparse
import gzip
import re
import sys

GT_SPLIT = re.compile(r"[/|]")

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--support", required=True)
ap.add_argument("--min-copies", type=int, required=True)
ap.add_argument("--min-carriers", type=int, required=True)
ap.add_argument("--min-reads", type=int, required=True)
args = ap.parse_args()

# pos -> {allele_idx: {sample_idx: reads}}
table = {}
with gzip.open(args.support, "rt") as handle:
    header = handle.readline().rstrip("\n").split("\t")
    c_pos, c_idx, c_cr = header.index("pos"), header.index("allele_idx"), header.index("carrier_reads")
    for line in handle:
        p = line.rstrip("\n").split("\t")
        reads = {}
        for item in p[c_cr].split(","):
            si, r = item.split(":")
            reads[int(si)] = int(r)
        table.setdefault(p[c_pos], {})[int(p[c_idx])] = reads

n_sites = n_gt = n_alleles = 0
out = sys.stdout
for line in sys.stdin:
    if line[0] == "#":
        out.write(line)
        continue
    pos = line.split("\t", 2)[1]
    extra = table.get(pos)
    if extra is None:
        out.write(line)
        continue
    p = line.rstrip("\n").split("\t")
    gt_col = p[8].split(":").index("GT")
    to_mask = set()
    for a, reads in extra.items():
        supported = [si for si, r in reads.items() if r >= args.min_reads]
        copies = 0
        for si in supported:
            gt = p[9 + si].split(":")[gt_col]
            copies += sum(1 for x in GT_SPLIT.split(gt) if x == str(a))
        if copies < args.min_copies or len(supported) < args.min_carriers:
            to_mask.update(reads)
            n_alleles += 1
        else:
            to_mask.update(si for si in reads if si not in supported)
    if to_mask:
        n_sites += 1
        for si in to_mask:
            fields = p[9 + si].split(":")
            ploidy = len(GT_SPLIT.split(fields[gt_col]))
            fields[gt_col] = "/".join(["."] * ploidy)
            p[9 + si] = ":".join(fields)
            n_gt += 1
    out.write("\t".join(p) + "\n")

sys.stderr.write("mask_weak_alleles: %d sites touched, %d genotypes set missing, %d alleles removed outright\n"
                 % (n_sites, n_gt, n_alleles))
