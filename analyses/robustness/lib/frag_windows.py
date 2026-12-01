#!/usr/bin/env python3
"""pseudo-scaffold windows for the assembly-fragmentation ladder
exponential scaffold lengths scaled to a target N50 (N50 = 1.678 x mean); last window truncated at scaffold end.
writes a 3-column BED (0-based, half-open) to stdout.
"""
import argparse
import random
import sys

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--chrom", required=True)
ap.add_argument("--length", type=int, required=True)
ap.add_argument("--n50", type=float, required=True)
ap.add_argument("--window", type=int, default=10000)
ap.add_argument("--seed", type=int, required=True)
args = ap.parse_args()

rng = random.Random(args.seed)
mean = args.n50 / 1.678
pos, scaffolds = 0, []
while pos < args.length:
    end = min(pos + max(1, int(rng.expovariate(1.0 / mean))), args.length)
    scaffolds.append((pos, end))
    pos = end

for start, end in scaffolds:
    w = start
    while w < end:
        sys.stdout.write("%s\t%d\t%d\n" % (args.chrom, w, min(w + args.window, end)))
        w += args.window

# realised N50, for the log
lens = sorted((e - s for s, e in scaffolds), reverse=True)
acc = 0
for x in lens:
    acc += x
    if acc >= args.length / 2:
        sys.stderr.write("frag_windows: %d scaffolds, realised N50 = %d\n" % (len(lens), x))
        break
