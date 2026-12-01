#!/usr/bin/env python
"""finite-sites neutral Tajima's D reference for the theta x missingness corner cells
(Supplementary Note 1, Table S5) -> neutral_tajimaD_corner_reference.tsv; N_WINDOWS env, default 40000.
modes: (no args) all 6 theta x ploidy, serial | <ploidy> <tag>  one group -> partial file, tag in {005, 025, 100}
"""
from __future__ import annotations

import os
import sys

import allel
import msprime
import numpy as np

sys.path.insert(0, "../../tajima_multiallelic_variance")
from eta_tajima import eta_stats  # noqa: E402  (the project's corrected eta-D)

# matched to ../config/sim_params.tsv
NE = 1_720_600
WINDOW_LEN = 10_000          # 100 kb sequence / 10 windows per replicate
N_IND = 10                   # sample_size
PLOIDIES = [2, 8]
N_WINDOWS = int(os.environ.get("N_WINDOWS", "40000"))
SEED = 20261120

# mu -> the theta label used in the arm names and in 01_corner_arms.R
THETAS = {
    "005": 7.267e-10,
    "025": 3.6335e-9,
    "100": 1.4534e-8,
}
THETA_LABEL = {"005": 0.005, "025": 0.025, "100": 0.100}

# (miss_pct, percent_missing_sites, percent_missing_genotypes), split as in ../config/sim_params.tsv
CELLS = [
    (0.00, 0, 0),
    (0.25, 12, 13),
    (0.75, 37, 38),
]

HEADER = ("ploidy\tmiss_pct\ttheta_lab\tmu\ttheta_nom\tn_chrom\tn_chrom_eff\t"
          "mean_D\tse_D\tn_windows\n")


def apply_vcfsim_missing(mat, ploidy, n_ind, pct_site, pct_geno, rng):
    """replay vcfsim's missing-data post-processing (whole sites, then whole individuals) on an allele matrix."""
    if pct_site > 0 and mat.shape[0] > 0:
        keep = rng.random(mat.shape[0]) >= (pct_site / 100.0)
        mat = mat[keep]
    if mat.shape[0] == 0:
        return mat

    k_ind = round((pct_geno / 100.0) * n_ind)
    if k_ind > 0:
        mat = mat.copy()
        n_sites = mat.shape[0]
        rand = rng.random((n_sites, n_ind))
        kth = min(k_ind, n_ind - 1)
        miss_ind = np.argpartition(rand, kth, axis=1)[:, :k_ind]
        for j in range(ploidy):
            cols = miss_ind * ploidy + j
            np.put_along_axis(mat, cols, -1, axis=1)
    return mat


def run_cell_group(ploidy, tag, n_windows=N_WINDOWS):
    """D floor for one (ploidy, theta) pair across the missingness cells, on one set of genealogies."""
    mu = THETAS[tag]
    rng = np.random.default_rng(SEED + 1000 * ploidy + int(tag))
    n_chrom = N_IND * ploidy
    theta_nom = 4 * NE * mu

    # ploidy=1 with population_size=2*NE matches vcfsim's timescale: theta = 4*NE*mu at every ploidy
    anc = msprime.sim_ancestry(
        samples=n_chrom,
        ploidy=1,
        population_size=2 * NE,
        sequence_length=WINDOW_LEN,
        recombination_rate=mu,          # the corner arms run r = mu
        num_replicates=n_windows,
        random_seed=int(rng.integers(1, 2**31)),
    )
    mats = []
    for ts in anc:
        mts = msprime.sim_mutations(
            ts, rate=mu, model=msprime.JC69(), discrete_genome=True,
            random_seed=int(rng.integers(1, 2**31)),
        )
        if mts.num_sites == 0:
            continue
        mats.append(mts.genotype_matrix().astype(np.int8))

    rows = []
    for miss_pct, pct_site, pct_geno in CELLS:
        mask_rng = np.random.default_rng(SEED + ploidy + int(tag))
        ds = []
        for mat in mats:
            m = apply_vcfsim_missing(mat, ploidy, N_IND, pct_site, pct_geno, mask_rng)
            if m.shape[0] == 0:
                continue
            gt = allel.GenotypeArray(m[:, :, None])   # ploidy-1 GT, -1 = missing
            s = eta_stats(gt)
            if s is not None and np.isfinite(s["tajimaD_eta"]):
                ds.append(s["tajimaD_eta"])
        d = np.asarray(ds)
        k_ind = round((pct_geno / 100.0) * N_IND)
        n_eff = (N_IND - k_ind) * ploidy
        se = d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else float("nan")
        rows.append((ploidy, miss_pct, THETA_LABEL[tag], mu, theta_nom,
                     n_chrom, n_eff, d.mean(), se, len(d)))
        print(f"ploidy {ploidy} theta {THETA_LABEL[tag]:.3f} miss {miss_pct:.0%} "
              f"(n_eff={n_eff}): mean D_eta = {d.mean():.4f} +/- {se:.4f} "
              f"(n_windows={len(d)})", flush=True)
    return rows


def write_rows(path, rows):
    with open(path, "w") as fh:
        fh.write(HEADER)
        for (ploidy, miss_pct, theta_lab, mu, theta_nom,
             n_chrom, n_eff, m, se, nw) in rows:
            fh.write(f"{ploidy}\t{miss_pct}\t{theta_lab}\t{mu}\t{theta_nom:.6f}\t"
                     f"{n_chrom}\t{n_eff}\t{m:.6f}\t{se:.6f}\t{nw}\n")


def main():
    if len(sys.argv) > 2:
        ploidy, tag = int(sys.argv[1]), sys.argv[2]
        rows = run_cell_group(ploidy, tag)
        out = f"neutral_tajimaD_corner_reference.p{ploidy}_t{tag}.tsv"
        write_rows(out, rows)
        print(f"wrote {out}", flush=True)
    else:
        rows = []
        for ploidy in PLOIDIES:
            for tag in THETAS:
                rows.extend(run_cell_group(ploidy, tag))
        write_rows("neutral_tajimaD_corner_reference.tsv", rows)
        print("wrote neutral_tajimaD_corner_reference.tsv", flush=True)


if __name__ == "__main__":
    main()
