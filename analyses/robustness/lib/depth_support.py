#!/usr/bin/env python3
"""depth and read-support summaries for the empirical arms (Supplementary Note 2)
depth    stdin: FORMAT/DP per site; writes the per-sample depth distribution
support  --multi: filtered multiallelic sites; stdin: raw vcf FORMAT/AD; writes one row per extra allele
"""
import argparse
import gzip
import re
import sys

GT_SPLIT = re.compile(r"[/|]")


def quantile(hist, total, q):
    target, acc = q * total, 0
    for depth in sorted(hist):
        acc += hist[depth]
        if acc >= target:
            return depth
    return 0


def run_depth(args):
    samples = [s.strip() for s in open(args.samples) if s.strip()]
    pops = {}
    for line in open(args.pops):
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2:
            pops[parts[0]] = parts[1]
    hists = [dict() for _ in samples]
    n_missing = [0] * len(samples)
    for line in sys.stdin:
        vals = line.rstrip("\t\n").split("\t")
        for i, v in enumerate(vals):
            if v == "." or v == "":
                n_missing[i] += 1
            else:
                d = int(v)
                h = hists[i]
                h[d] = h.get(d, 0) + 1
    out = sys.stdout
    out.write("arm\tsample\tpopulation\tn_sites\tn_no_depth\tmean_dp\tmedian_dp\tq25_dp\tq75_dp\tfrac_dp_ge%d\n" % args.min_dp)
    for i, s in enumerate(samples):
        h = hists[i]
        total = sum(h.values())
        if total == 0:
            continue
        mean = sum(d * c for d, c in h.items()) / total
        ge = sum(c for d, c in h.items() if d >= args.min_dp) / total
        out.write("%s\t%s\t%s\t%d\t%d\t%.3f\t%d\t%d\t%d\t%.4f\n" % (
            args.arm, s, pops.get(s, "NA"), total, n_missing[i], mean,
            quantile(h, total, 0.5), quantile(h, total, 0.25), quantile(h, total, 0.75), ge))


def run_support(args):
    # filtered multiallelic sites: pos -> (alleles, genotypes as allele-index lists)
    sites = {}
    opener = gzip.open if args.multi.endswith(".gz") else open
    with opener(args.multi, "rt") as handle:
        for line in handle:
            p = line.rstrip("\n").split("\t")
            alleles = [p[2]] + p[3].split(",")
            gts = []
            for g in p[4:]:
                gts.append([int(a) for a in GT_SPLIT.split(g) if a not in (".", "")])
            sites[p[1]] = (alleles, gts)
    out = sys.stdout
    out.write("chrom\tpos\tn_alleles_observed\tallele\tallele_idx\trank\tcopies\tcarriers\treads_total\treads_min_carrier\tcarrier_reads\n")
    n_seen = 0
    for line in sys.stdin:
        p = line.rstrip("\n").split("\t")
        if p[1] not in sites:
            continue
        alleles, gts = sites.pop(p[1])
        n_seen += 1
        raw_alleles = [p[2]] + p[3].split(",")
        raw_idx = {a: i for i, a in enumerate(raw_alleles)}
        ads = [x.split(",") for x in p[4:]]
        copies = [0] * len(alleles)
        for g in gts:
            for a in g:
                copies[a] += 1
        order = sorted(range(len(alleles)), key=lambda a: (-copies[a], a))
        n_obs = sum(1 for c in copies if c > 0)
        for rank, a in enumerate(order, start=1):
            if rank < 3 or copies[a] == 0:
                continue
            ri = raw_idx.get(alleles[a])
            carrier_reads = []
            for si, g in enumerate(gts):
                if a not in g:
                    continue
                reads = -1
                if ri is not None and si < len(ads) and ri < len(ads[si]) and ads[si][ri].isdigit():
                    reads = int(ads[si][ri])
                carrier_reads.append((si, reads))
            known = [r for _, r in carrier_reads if r >= 0]
            out.write("%s\t%s\t%d\t%s\t%d\t%d\t%d\t%d\t%s\t%s\t%s\n" % (
                p[0], p[1], n_obs, alleles[a], a, rank, copies[a], len(carrier_reads),
                sum(known) if known else "NA", min(known) if known else "NA",
                ",".join("%d:%d" % cr for cr in carrier_reads)))
    sys.stderr.write("support: %d multiallelic sites matched in the raw vcf, %d not found\n" % (n_seen, len(sites)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("depth")
    d.add_argument("--arm", required=True)
    d.add_argument("--samples", required=True)
    d.add_argument("--pops", required=True)
    d.add_argument("--min-dp", type=int, default=5)
    s = sub.add_parser("support")
    s.add_argument("--multi", required=True)
    args = ap.parse_args()
    if args.cmd == "depth":
        run_depth(args)
    else:
        run_support(args)


if __name__ == "__main__":
    main()
