# robustness → Figures S3–S6, Tables S3 and S5, Supplementary Notes 1–4

Robustness analyses: high θ with high missingness, read support for multiallelic calls,
ddRAD-like data, and degraded data. Scripts read the sibling modules
(`../polyploid_multiallele/`, `../empirical-tests/`, `../tajima_multiallelic_variance/`)
and write only under this directory.

| Analysis | Manuscript |
|---|---|
| θ × missingness corner simulations | Results ("Accuracy when θ and missingness are both high"), Figure S3, Table S5, Supplementary Note 1 |
| Sequencing depth and read support for multiallelic calls | Supplementary Note 2, Table S3 (depth column), Figure S4 |
| In-silico ddRAD: scale of analysis, and Tajima's D on pooled loci | Supplementary Note 3, Figure S5 |
| Controlled degradation of the ddRAD and whole-genome data | Supplementary Note 4, Figure S6 |

## Scripts

Numbered in execution order; all run under SLURM, submitted from this directory. Every
analysis runs pixy 2.2.3 (env `empirical_tests_pixy` from `../empirical-tests/envs/pixy.yml`,
or `pixy` inside the simulation harness), as for the other figures.

| Script | Purpose |
|---|---|
| `01_theta_miss_submit.sh` | Submit the 30 θ × missingness corner arms in `config/sim_params.tsv` through the unmodified harness in `../polyploid_multiallele/` |
| `02_depth_support.sbatch` | Per-sample depth over retained sites; copies, carriers and supporting reads for every additional allele at multiallelic SNPs |
| `03_uplift_ladder.sbatch` | The multiallelic increase in π and d<sub>xy</sub> under five read-support requirements (`config/support_levels.tsv`) |
| `04_rad_build.sbatch` | In-silico ddRAD digest of each reference (`config/enzymes.tsv`); subset the filtered all-sites VCFs to the loci |
| `05_rad_scales.sbatch` | pixy per locus and in 10 kb / 100 kb / 1 Mb windows, on the ddRAD datasets and on the whole-genome data |
| `06_rad_degrade.sbatch` | Site-thinning, locus-dropout and assembly-fragmentation ladders (`config/ladders.tsv`) |
| `07_pooled_d.sbatch` | Tajima's D per locus and pooled across dispersed loci, by simulation (`config/pooled_d_arms.tsv`) |

`analysis/` turns their outputs into the summary tables behind the figures; see
[`analysis/README.md`](analysis/README.md).

## Run order

```bash
./01_theta_miss_submit.sh --dry-run       # then without --dry-run; ~500 CPU-h
sbatch 07_pooled_d.sbatch                 # independent
j02=$(sbatch --parsable 02_depth_support.sbatch)
sbatch --dependency=afterok:${j02} 03_uplift_ladder.sbatch
j04=$(sbatch --parsable 04_rad_build.sbatch)
sbatch --dependency=afterok:${j04} 05_rad_scales.sbatch
sbatch --dependency=afterok:${j04} 06_rad_degrade.sbatch
```

Smoke tests before the full arrays: `REPS=1 sbatch --array=1,11,21 06_rad_degrade.sbatch`
(one replicate of each ladder) and `REPS_PER_TASK=1 sbatch --array=1,51 07_pooled_d.sbatch`.

The scripts expect the empirical module's filtered all-sites VCFs, raw GATK VCFs and
single-chromosome reference FASTAs under `../empirical-tests/data/`. `EMP_DIR`,
`POLY_DIR` and `EMP_INPUT_DIR` in `lib/common.sh` point elsewhere if needed.

## Design notes

- **Corner arms.** θ ∈ {0.005, 0.025, 0.100} × missingness {0, 25, 75%} × ploidy
  {2n, 8n}. `recombination_rate` equals each arm's own `mu`, as in the two-population
  θ arms of Figure 4. Two-population arms reuse the seed block of their 0% counterpart
  in Figure 4 (`dxy_{dip,oct}_2pop_theta*`), which supplies the 0% row; the six
  one-population `_miss00` arms are new because the one-population θ arms of Figure 4
  ran at `r = 0` with π only.
- **Read support.** The filtered VCF has `FORMAT/AD` stripped, so allelic depths are
  taken from the raw GATK VCF at the same positions and matched by allele sequence.
- **Support ladder.** Weakly supported additional alleles are removed by setting the
  carrier genotypes to missing; sites are never dropped. Excluding singletons also
  removes real rare alleles, so each level is a lower bound on the increase, not an
  error estimate.
- **ddRAD datasets.** Loci are fragments between adjacent cut sites of different enzymes
  inside the 300–400 bp size window. Invariant sites inside each locus are kept. This
  reproduces the spatial structure of ddRAD data, not allele dropout, PCR duplication
  or uneven coverage among loci.
- **Pooled estimates** are a ratio of sums over pixy's raw count columns in the
  per-locus output; no separate pixy run.

## Data

`data/aggregated/` is the only part of `data/` that is tracked:

| File | Written by | Read by |
|---|---|---|
| `*_miss*.tsv` (30 corner arms, Git LFS) | `01_theta_miss_submit.sh` (harness `03_concat_and_analyze.sh`) | `analysis/01_corner_arms.R` |
| `<arm>.depth_per_sample.tsv` | `02_depth_support.sbatch` | `analysis/02_depth_support.R` |
| `<arm>.rad_digest_summary.tsv`, `<arm>.<pair>.loci.tsv` | `04_rad_build.sbatch` | `analysis/05_rad_compare.R` |

Everything else under `data/` (ddRAD VCFs, pixy outputs, degradation and pooled-D
replicates) is regenerated by the scripts above. The summary tables in `analysis/`
are enough to redraw Figures S3–S6 and to reproduce every number in the text
(`../../figures/Inline_statistical_tests_robustness.R`).

## Layout

| Path | Holds |
|---|---|
| `config/` | parameter tables |
| `envs/` | `calib_d.yml`, the environment for the corner Tajima's D reference |
| `lib/` | shared shell helpers and the Python workers |
| `analysis/` | R/Python that turns `data/` into summary tables |
| `data/` | outputs; only `data/aggregated/` is tracked |
| `logs/` | SLURM logs (not tracked) |
