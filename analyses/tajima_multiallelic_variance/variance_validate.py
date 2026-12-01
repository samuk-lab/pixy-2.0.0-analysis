#!/usr/bin/env python
"""calibration of the eta-substituted tajima's d variance at true polyploidy, simulated with msprime.
sweeps ploidy x mutation model (infinite, jc69) x recombination (r=0, r=mu); writes results/variance_sweep.tsv.
env: pixy-py311-test (pixy + scikit-allel + msprime), PYTHONPATH -> pixy checkout; override reps with N_REPS.
"""

from __future__ import annotations

import os
import sys
from collections import Counter

import allel
import msprime
import numpy as np
from allel import GenotypeArray

from pixy.calc import _harmonic_sum, calc_tajima_d_stdev

# matched to config/sim_params.tsv tajimaD arms (the Figure 2/3 regime)
NE = 1_720_600
MU = 5.49e-9
WINDOW_LEN = 10_000
N_IND = 10
PLOIDIES = [2, 4, 6, 8]
N_REPS = int(os.environ.get("N_REPS", "2000"))
SEED = 20260715

# r=0: tajima's variance derived, sd(D)=1 target; r=mu: figure 2/3 arms
RECOMB = {"r0": 0.0, "rmu": MU}


def both_stats(gt: GenotypeArray):
    """tajima's d by site counting (D_old) and mutation counting (D_new); None if no usable variation."""
    ac = gt.count_alleles()
    if int(np.count_nonzero(ac.sum(axis=1))) == 0:
        return None

    raw_pi = float(np.sum(allel.mean_pairwise_difference(ac=ac, fill=0)))
    variant = ac[ac[:, 1:].sum(axis=1) != 0]
    if variant.shape[0] == 0:
        return None

    n_per = variant.sum(axis=1)
    k_per = np.count_nonzero(variant, axis=1)

    # one tally per variant row, keyed by n; k==1 alt-fixed rows count as segregating
    site_counts: Counter = Counter(int(x) for x in n_per.tolist())
    # branch: sum of (k-1) over rows with k>=2
    eta_counts: Counter = Counter()
    for n_i, k_i in zip(n_per.tolist(), k_per.tolist(), strict=True):
        if k_i >= 2:
            eta_counts[int(n_i)] += int(k_i) - 1

    # denominator inputs shared by both arms (pixy's pooled-mean-n form)
    per_site_n = ac.sum(axis=1)
    total_allele_count = int(per_site_n[per_site_n > 0].sum())
    num_sites = int(np.count_nonzero(per_site_n))

    def theta_and_d(counter):
        th = 0.0
        for n_i, c in counter.items():
            a1 = float(_harmonic_sum(int(n_i)))
            if a1 > 0:
                th += c / a1
        sd = calc_tajima_d_stdev(
            total_allele_count=total_allele_count,
            num_sites=num_sites,
            num_mutations=int(sum(counter.values())),
        )
        d = (raw_pi - th) / sd if sd > 0 else float("nan")
        return th, d

    th_old, d_old = theta_and_d(site_counts)
    th_new, d_new = theta_and_d(eta_counts)

    n_var = int(variant.shape[0])
    return {
        "D_old": d_old,
        "D_new": d_new,
        "thetaW_old": th_old,
        "thetaW_new": th_new,
        "n_var_sites": float(n_var),
        # fraction of variant sites with >2 alleles
        "multi_frac": float(np.count_nonzero(k_per > 2) / n_var),
        "max_k": float(k_per.max()),
    }


def run_cell(ploidy, model, n_reps, recomb_label="r0"):
    """one (ploidy x mutation model x recombination) cell, returns per-rep rows."""
    rng = np.random.default_rng(
        SEED + 1000 * ploidy + (0 if model == "infinite" else 7)
        + (0 if recomb_label == "r0" else 13)
    )
    n_chrom = N_IND * ploidy

    # ploidy=1 with population_size=2*NE reproduces the vcfsim timescale (theta = 4*NE*mu)
    anc = msprime.sim_ancestry(
        samples=n_chrom,
        ploidy=1,
        population_size=2 * NE,
        sequence_length=WINDOW_LEN,
        recombination_rate=RECOMB[recomb_label],
        num_replicates=n_reps,
        random_seed=int(rng.integers(1, 2**31)),
    )

    rows = []
    for ts in anc:
        if model == "infinite":
            mts = msprime.sim_mutations(
                ts, rate=MU, discrete_genome=False,
                random_seed=int(rng.integers(1, 2**31)),
            )
        else:
            mts = msprime.sim_mutations(
                ts, rate=MU, model=msprime.JC69(), discrete_genome=True,
                random_seed=int(rng.integers(1, 2**31)),
            )
        if mts.num_sites == 0:
            continue
        mat = mts.genotype_matrix().astype(np.int8)
        gt = GenotypeArray(mat[:, :, None])
        s = both_stats(gt)
        if s is None or not np.isfinite(s["D_old"]) or not np.isfinite(s["D_new"]):
            continue
        rows.append(s)
    return rows


def summarize(ploidy, model, rows, recomb_label="r0"):
    d_old = np.array([r["D_old"] for r in rows])
    d_new = np.array([r["D_new"] for r in rows])
    mf = np.array([r["multi_frac"] for r in rows])
    mk = np.array([r["max_k"] for r in rows])
    n = len(rows)
    # se(sd) ~ sd/sqrt(2(n-1)) for an approximately normal sample
    se_sd_old = d_old.std(ddof=1) / np.sqrt(2 * (n - 1))
    se_sd_new = d_new.std(ddof=1) / np.sqrt(2 * (n - 1))
    print(
        f"ploidy={ploidy} n_chrom={N_IND*ploidy} model={model} recomb={recomb_label} reps={n}\n"
        f"  multiallelic frac of variant sites: {mf.mean():.4f}  (mean max k = {mk.mean():.2f})\n"
        f"  D_old : mean={d_old.mean():+.4f}  sd={d_old.std(ddof=1):.4f} +/- {se_sd_old:.4f}\n"
        f"  D_new : mean={d_new.mean():+.4f}  sd={d_new.std(ddof=1):.4f} +/- {se_sd_new:.4f}",
        flush=True,
    )
    return {
        "ploidy": ploidy, "n_chrom": N_IND * ploidy, "model": model,
        "recomb": recomb_label, "reps": n,
        "multi_frac": mf.mean(), "mean_max_k": mk.mean(),
        "mean_D_old": d_old.mean(), "sd_D_old": d_old.std(ddof=1), "se_sd_old": se_sd_old,
        "mean_D_new": d_new.mean(), "sd_D_new": d_new.std(ddof=1), "se_sd_new": se_sd_new,
    }


def main():
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "results", "variance_sweep.tsv")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    summaries = []
    for recomb_label in ["r0", "rmu"]:
        for model in ["infinite", "jc69"]:
            for ploidy in PLOIDIES:
                rows = run_cell(ploidy, model, N_REPS, recomb_label)
                if not rows:
                    print(f"ploidy={ploidy} model={model} recomb={recomb_label}: no usable reps",
                          file=sys.stderr)
                    continue
                summaries.append(summarize(ploidy, model, rows, recomb_label))
                print(flush=True)

    cols = list(summaries[0].keys())
    with open(out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for s in summaries:
            fh.write("\t".join(str(s[c]) for c in cols) + "\n")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
