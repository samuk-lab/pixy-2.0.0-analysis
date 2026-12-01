# robustness/analysis — summary tables

Turns the outputs in `../data/` into the summary tables read by
`../../../figures/Figure_S{3,4,5,6}_*.R` and
`../../../figures/Inline_statistical_tests_robustness.R`. Each script also prints its
main results to the log and writes a diagnostic plot to `figs/` (not tracked).

Run them under SLURM rather than on a login node: the corner-arm and ddRAD scripts hold
several million rows in long form.

```bash
sbatch --job-name=rob_a01 analysis/run_analysis.sbatch 01_corner_arms.R
# the ddRAD script needs more memory and time:
sbatch --job-name=rob_05 --partition=intel --mem=96G --time=04:00:00 \
       analysis/run_analysis.sbatch 05_rad_compare.R
```

`run_analysis.sbatch` loads R (tested with R 4.5.2 and the tidyverse) and runs the named
script from this directory.

| Script | Manuscript | Writes |
|---|---|---|
| `01b_calibrate_corner_tajimaD.py` + `01b_calibrate_corner.sbatch` + `01b_merge_corner_reference.sbatch` | Supplementary Note 1, Table S5 | `neutral_tajimaD_corner_reference.tsv` |
| `01_corner_arms.R` | Results, Figure S3, Table S5 | `corner_summary.tsv`, `corner_bias_table.tsv`, `per_rep_corner.tsv` (not tracked) |
| `02_depth_support.R` | Supplementary Note 2, Table S3, Figure S4a–b | `depth_per_sample_table.tsv`, `depth_per_population.tsv`, `support_breakdown.tsv`, `support_by_copies.tsv` |
| `03_uplift_ladder.R` | Supplementary Note 2, Figure S4c | `uplift_ladder.tsv`, `uplift_ladder_summary.tsv` |
| `04_multiallelic_frac.R` | Supplementary Note 2 | `multiallelic_frac_observed.tsv`, `multiallelic_frac_curve.tsv` |
| `05_rad_compare.R` | Supplementary Notes 3 and 4, Figures S5a–b, S6 | `rad_digest_table.tsv`, `rad_footprint.tsv`, `rad_window_error.tsv`, `rad_window_error_overall.tsv`, `rad_recommendations.tsv`, `rad_degrade_error.tsv` |
| `06_pooled_d.R` | Supplementary Note 3, Figure S5c | `pooled_d_summary.tsv`, `pooled_d_per_locus.tsv`, `pooled_d_per_locus_single.tsv` |

Run `01b` before `01_corner_arms.R`: the Tajima's D rows of the corner tables need the
simulated finite-sites reference, and are left NA without it.

```bash
j=$(sbatch --parsable analysis/01b_calibrate_corner.sbatch)
sbatch --dependency=afterok:$j analysis/01b_merge_corner_reference.sbatch
```

## Notes

- **Expectations.** The finite-sites expectations follow
  `../../polyploid_multiallele/analysis/`. Hudson's F<sub>ST</sub> is scored against
  the infinite-sites (coalescent) value for the biallelic estimator and against the
  finite-sites value 1 − E[π<sub>w</sub>]/E[d<sub>xy</sub>] for the multiallelic-aware
  estimator. Tajima's D is scored against a floor simulated for each of the 18
  single-population cells by `01b_calibrate_corner_tajimaD.py`, the corner-cell version
  of `../../polyploid_multiallele/analysis/calibrate_neutral_tajimaD.py`.
- **Within-population π.** The two-population corner arms report π within each
  population, whose expectation is not θ/(1 + 4θ/3): lineages that do not coalesce
  before the split coalesce in the larger ancestral population. `01_corner_arms.R`
  scores it against E[π<sub>w</sub>], using the same term as
  `../../polyploid_multiallele/analysis/11_dxy_fst_theta_sweep.R`.
- **Monte Carlo error.** MCSE is computed on replicate means, not on window rows: the
  10 windows of a replicate come from one simulation and are correlated.
  `se_mean_windows` keeps the window-level definition used for Table S2; `mcse` is the
  value in Table S5.
- **Pooled estimates** are ratios of sums over pixy's `count_diffs` and
  `count_comparisons` columns. `../lib/run_pixy_scales.sh` does not pass
  `--fst_components`, so a pooled F<sub>ST</sub> cannot be formed from these outputs;
  every per-window F<sub>ST</sub> result is unaffected.
- **Environments.** `envs/calib_d.yml` (msprime, scikit-allel, pixy 2.2.3) is built on
  first use by `01b_calibrate_corner.sbatch`. `activate_env` (from
  `../../empirical-tests/lib/common.sh`) cannot switch environments twice in one script;
  reach a second environment with `conda run -n <env>`, as `../07_pooled_d.sbatch` does.
