#!/usr/bin/env python
"""finite-sites neutral E[D] of the multiallelic-corrected Tajima's D per (ploidy, missingness) cell.
replays vcfsim's missing-data masking on finite-sites JC69 msprime windows.
usage: calibrate_neutral_tajimaD.py [ploidy]  (no arg: all -> neutral_tajimaD_reference.tsv; else .p<ploidy>.tsv)
"""
from __future__ import annotations

import os
import sys

import allel
import msprime
import numpy as np

sys.path.insert(0, "../../tajima_multiallelic_variance")
from eta_tajima import eta_stats  # noqa: E402  (project's corrected eta-D)

# matched to config/sim_params.tsv tajimaD arms
NE = 1_720_600
MU = 5.49e-9
WINDOW_LEN = 10_000          # 100 kb sequence / 10 windows per replicate
N_IND = 10                   # diploid-equivalent samples per population (sample_size)
PLOIDIES = [2, 4, 6, 8]      # -> n_chrom = 20, 40, 60, 80 sampled gene copies
N_WINDOWS = int(os.environ.get("N_WINDOWS", "80000"))
SEED = 20260628

# (miss_pct, percent_missing_sites, percent_missing_genotypes) as in config/sim_params.tsv
CELLS = [
    (0.00,  0,  0),
    (0.10,  5,  5),
    (0.25, 12, 13),
    (0.50, 25, 25),
    (0.75, 37, 38),
]

HEADER = "ploidy\tmiss_pct\tn_chrom\tn_chrom_eff\tmean_D\tse_D\tn_windows\n"


def apply_vcfsim_missing(mat, ploidy, n_ind, pct_site, pct_geno, rng):
    """replay vcfsim's missing-data masking on a (n_sites, n_chrom) allele matrix; -1 = missing."""
    # missing sites: drop variant sites ~Bernoulli(pct_site)
    if pct_site > 0 and mat.shape[0] > 0:
        keep = rng.random(mat.shape[0]) >= (pct_site / 100.0)
        mat = mat[keep]
    if mat.shape[0] == 0:
        return mat

    # missing genotypes: fixed k_ind whole individuals per site
    k_ind = round((pct_geno / 100.0) * n_ind)  # round() = vcfsim's rounding
    if k_ind > 0:
        mat = mat.copy()
        n_sites = mat.shape[0]
        rand = rng.random((n_sites, n_ind))
        kth = min(k_ind, n_ind - 1)
        miss_ind = np.argpartition(rand, kth, axis=1)[:, :k_ind]  # (n_sites, k_ind)
        for j in range(ploidy):
            cols = miss_ind * ploidy + j
            np.put_along_axis(mat, cols, -1, axis=1)
    return mat


def run_ploidy(ploidy, n_windows=N_WINDOWS):
    """finite-sites D floor for one ploidy; genealogies shared across missingness cells."""
    rng = np.random.default_rng(SEED + 1000 * ploidy)
    n_chrom = N_IND * ploidy

    # ploidy=1 + population_size=2*NE matches vcfsim's coalescent timescale
    # (theta = 4*NE*mu at every ploidy); only n_chrom varies
    anc = msprime.sim_ancestry(
        samples=n_chrom,
        ploidy=1,
        population_size=2 * NE,
        sequence_length=WINDOW_LEN,
        recombination_rate=MU,
        num_replicates=n_windows,
        random_seed=int(rng.integers(1, 2**31)),
    )
    mats = []
    for ts in anc:
        # finite-sites JC69: discrete genome + recurrent mutation -> multiallelic sites
        mts = msprime.sim_mutations(
            ts, rate=MU, model=msprime.JC69(), discrete_genome=True,
            random_seed=int(rng.integers(1, 2**31)),
        )
        if mts.num_sites == 0:
            continue
        mats.append(mts.genotype_matrix().astype(np.int8))  # (n_sites, n_chrom)

    rows = []
    for miss_pct, pct_site, pct_geno in CELLS:
        mask_rng = np.random.default_rng(SEED + ploidy)  # same masks reproducibly
        ds = []
        for mat in mats:
            m = apply_vcfsim_missing(mat, ploidy, N_IND, pct_site, pct_geno, mask_rng)
            if m.shape[0] == 0:
                continue
            gt = allel.GenotypeArray(m[:, :, None])  # ploidy-1 GT, -1 = missing
            s = eta_stats(gt)
            if s is not None and np.isfinite(s["tajimaD_eta"]):
                ds.append(s["tajimaD_eta"])
        d = np.asarray(ds)
        k_ind = round((pct_geno / 100.0) * N_IND)
        n_chrom_eff = (N_IND - k_ind) * ploidy
        se = d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else float("nan")
        rows.append((ploidy, miss_pct, n_chrom, n_chrom_eff, d.mean(), se, len(d)))
        print(f"ploidy {ploidy} miss {miss_pct:.0%} (n_eff={n_chrom_eff}): "
              f"mean D_eta = {d.mean():.4f} +/- {se:.4f}  (n_windows={len(d)})",
              flush=True)
    return rows


def write_rows(path, rows):
    with open(path, "w") as fh:
        fh.write(HEADER)
        for ploidy, miss_pct, n_chrom, n_eff, m, se, nw in rows:
            fh.write(f"{ploidy}\t{miss_pct}\t{n_chrom}\t{n_eff}\t{m:.6f}\t{se:.6f}\t{nw}\n")


def main():
    if len(sys.argv) > 1:
        # single-ploidy worker -> partial file (for parallel runs)
        ploidy = int(sys.argv[1])
        rows = run_ploidy(ploidy)
        out = f"neutral_tajimaD_reference.p{ploidy}.tsv"
        write_rows(out, rows)
        print(f"wrote {out}", flush=True)
    else:
        # all ploidies (serial) -> merged reference
        rows = []
        for ploidy in PLOIDIES:
            rows.extend(run_ploidy(ploidy))
        write_rows("neutral_tajimaD_reference.tsv", rows)
        print("wrote neutral_tajimaD_reference.tsv", flush=True)


if __name__ == "__main__":
    main()
