# pixy 2.0.0 — analysis code

Data-generation and figure code for the pixy 2.0.0 manuscript. pixy 2.0.0 extends
[pixy](https://github.com/ksamuk/pixy) — an estimator of population-genetic summary
statistics from VCFs — with multicore support, polyploid genotypes, and
multiallelic-aware estimators of π, d<sub>xy</sub>, Watterson's θ, Tajima's D, and
F<sub>ST</sub>. This repository contains everything needed to reproduce the paper's
five main figures, six supplementary figures, its tables, and the numbers reported
in the text. It does not contain the manuscript itself.

> Companion analysis code for the **pixy 2.0.0** manuscript (Samuk et al., full
> citation forthcoming).

---

## Overview

The paper validates the new features against theory, simulation, and real data.
Each figure is drawn by one script in `figures/`, which reads a small summary table
produced by a pipeline in `analyses/`:

- **Multicore performance (Figure 2)** — runtime and peak memory of pixy 2.x versus
  the previous release across 1–16 cores.
- **Polyploid estimators (Figures 3 and S2)** — bias of π, d<sub>xy</sub>, θ<sub>W</sub>,
  and Tajima's D across four ploidy levels and five missingness levels, compared to
  finite-sites expectations, plus a diploid cross-version check of old pixy against 2.0.0.
- **Multiallelic-aware estimators (Figure 4)** — biallelic versus multiallelic-aware
  π, d<sub>xy</sub>, and Hudson's F<sub>ST</sub> across a θ sweep.
- **Empirical demonstration (Figure 5)** — the `--include_multiallelic_snps` flag on
  real data from *Anopheles gambiae* (2n) and *Arabidopsis arenosa* (4n).
- **Citation footprint (Figure S1)** — counts of papers citing pixy, from OpenAlex.
- **High θ and high missingness together (Figure S3, Table S5)** — the polyploid
  simulations repeated at the corners of the θ × missingness plane.
- **Read support for multiallelic calls (Figure S4, Table S3)** — sequencing depth
  and read support behind the multiallelic increase in the empirical data.
- **ddRAD and degraded data (Figures S5 and S6)** — the empirical data digested in
  silico into ddRAD loci, the scale of analysis for such data, Tajima's D on pooled
  loci, and estimates as sites or loci are removed or the assembly fragmented.

The finite-sites Tajima's D reference line in Figure 3 is calibrated from the theory
in `analyses/tajima_multiallelic_variance/`.

Each figure and its inputs:

| Figure / table | Script (`figures/`) | Input |
|---|---|---|
| Figure 1 (overview) | `Figure_1_pixy_overview.sh` | none — hand-built SVG |
| Figure 2 (performance) | `Figure_2_Performance.R` | `benchmark_multicore/data/results/all_cells_long.tsv` |
| Figure 3 (polyploid) | `Figure_3_Polyploid.R` | `polyploid_multiallele/analysis/{missingness_summary,thetaw_tajimaD_summary,per_rep_*}.tsv` |
| Figure 4 (multiallelic) | `Figure_4_Multiallelic.R` | `polyploid_multiallele/analysis/{multiallelic_frac_summary,dxy_fst_theta_summary}.tsv` |
| Figure 5 (empirical) | `Figure_5_Empirical.R` | `empirical-tests/data/aggregated/{anopheles,arenosa}.joined.tsv`, `config/arms.tsv` |
| Figure S1 (citations) | `Figure_S1_Citations.R` | `citation_network/pixy_citer_topic_network_output/{pixy_citations_per_year,subject_counts}.csv` |
| Figure S2 (diploid old/new) | `Figure_S2_Diploid_OldNew.R` | `polyploid_multiallele/analysis/per_seed_diploid.tsv` |
| Figure S3 (corner simulations) | `Figure_S3_Corner.R` | `robustness/analysis/corner_summary.tsv` |
| Figure S4 (read support) | `Figure_S4_Support.R` | `robustness/analysis/{depth_per_sample_table,support_by_copies,uplift_ladder_summary}.tsv` |
| Figure S5 (ddRAD) | `Figure_S5_ddRAD.R` | `robustness/analysis/{rad_window_error_overall,rad_footprint,pooled_d_summary}.tsv` |
| Figure S6 (degraded data) | `Figure_S6_Degrade.R` | `robustness/analysis/rad_degrade_error.tsv` |
| In-text stats / Table S2 | `Inline_statistical_tests.R` | the summaries above plus the raw per-arm TSVs |
| In-text stats for the robustness analyses / Tables S3 (depth) and S5 | `Inline_statistical_tests_robustness.R` | the `robustness/analysis/` summaries |

---

## Repository structure

```
github_analysis/
├── figures/                            # one script per manuscript figure
│   ├── Figure_1_pixy_overview.sh          # Fig 1 schematic (hand-built SVG)
│   ├── Figure_2_Performance.R             # Fig 2  (reads benchmark_multicore)
│   ├── Figure_3_Polyploid.R               # Fig 3  (reads polyploid_multiallele)
│   ├── Figure_4_Multiallelic.R            # Fig 4  (reads polyploid_multiallele)
│   ├── Figure_5_Empirical.R               # Fig 5  (reads empirical-tests)
│   ├── Figure_S1_Citations.R              # Fig S1 (reads citation_network)
│   ├── Figure_S2_Diploid_OldNew.R         # Fig S2 (reads polyploid_multiallele)
│   ├── Figure_S3_Corner.R                 # Fig S3 (reads robustness)
│   ├── Figure_S4_Support.R                # Fig S4 (reads robustness)
│   ├── Figure_S5_ddRAD.R                  # Fig S5 (reads robustness)
│   ├── Figure_S6_Degrade.R                # Fig S6 (reads robustness)
│   ├── Inline_statistical_tests.R         # in-text statistics + Table S2
│   ├── Inline_statistical_tests_robustness.R  # in-text statistics for robustness
│   ├── figure_theme.R                     # shared ggplot2 theme + palettes
│   └── figs/                              # rendered figure PDFs + inline_stats*.md
├── analyses/
│   ├── benchmark_multicore/            # multicore runtime + memory       → Figure 2
│   ├── polyploid_multiallele/          # ploidy × missingness × θ sims     → Figures 3, 4, S2
│   ├── empirical-tests/                # Anopheles + A. arenosa real data  → Figure 5
│   ├── citation_network/              # OpenAlex citation pull            → Figure S1
│   ├── tajima_multiallelic_variance/  # finite-sites Tajima's D theory    (Fig 3 reference line)
│   └── robustness/                    # robustness analyses               → Figures S3–S6, Tables S3, S5
├── README.md
└── LICENSE
```

Each `analyses/` subfolder has its own README describing the pipeline that
regenerates its summary tables.

---

## Reproducing the figures

The summary tables are included, so all eleven figures render without rerunning the
pipelines:

```sh
cd figures
bash Figure_1_pixy_overview.sh
for f in Figure_2_Performance Figure_3_Polyploid Figure_4_Multiallelic \
         Figure_5_Empirical Figure_S1_Citations Figure_S2_Diploid_OldNew \
         Figure_S3_Corner Figure_S4_Support Figure_S5_ddRAD Figure_S6_Degrade; do
  Rscript $f.R
done
Rscript Inline_statistical_tests.R
Rscript Inline_statistical_tests_robustness.R
```

`Inline_statistical_tests.R` rebuilds the in-text statistics and Table S2 from the
per-arm simulation tables, and `Inline_statistical_tests_robustness.R` does the same for
the analyses in `robustness/`. Both outputs are also provided precomputed in
`figures/figs/`. The per-arm simulation tables (88 in `polyploid_multiallele/data/aggregated/`,
~360 MB, and 30 in `robustness/data/aggregated/`, ~100 MB) are stored with Git LFS;
run `git lfs pull` after cloning.

The `analyses/` pipelines were written for the UCR HPCC (SLURM + conda), and their
`.sbatch` scripts carry absolute cluster paths, so they document the analysis rather
than run turnkey elsewhere. Other large intermediate data are not included, since
they are bulky and regeneratable: the simulated and empirical VCFs, pixy outputs, and
the per-replicate cells under `tajima_multiallelic_variance/data/` (~4 GB). Run the
matching pipeline to rebuild them.

---

## Dependencies

### R (figures)

R 4.4.2, with `tidyverse`, `patchwork`, `ggh4x`, `ggrepel`, `RColorBrewer`, and `scales`. PDF
output uses `cairo_pdf`. See `figures/README.md`.

### Pipelines

Each analysis builds its own conda environments from the `envs/*.yml` files in its
folder (pixy, vcfsim, vcftools, GATK, and so on). See the per-module READMEs.

---

## License

MIT — see `LICENSE`.
