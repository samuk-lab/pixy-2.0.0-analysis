#!/usr/bin/env Rscript
# watterson's theta + tajima's D on the 1-pop polyploid arms vs finite-sites expectations
# reads data/aggregated/*.tsv + neutral_tajimaD_reference.tsv
# -> thetaw_tajimaD_summary.tsv, per_rep_thetaw_tajimaD.tsv, figs/07_thetaw_tajimaD.pdf

suppressPackageStartupMessages({
    library(tidyverse)
})

fig_dir <- "figs"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

sim_params <- read_tsv("../config/sim_params.tsv", show_col_types = FALSE)

# E[theta_W] = (1 - P_mono) / a_n, P_mono = 4 (theta/3)^(n) / (4 theta/3)^(n), x^(n) rising factorial
e_thetaW_jc69 <- function(theta, n) {
    if (n < 2) return(NA_real_)
    a_n <- sum(1 / seq_len(n - 1))
    log_p_mono <- log(4) +
        (lgamma(theta / 3 + n)     - lgamma(theta / 3)) -
        (lgamma(4 * theta / 3 + n) - lgamma(4 * theta / 3))
    (1 - exp(log_p_mono)) / a_n
}

# E[theta*] = E[s*] / a_n, E[s*] = 3 - 4 theta^(n) / (4 theta/3)^(n)  (Tajima 1996 eq 15)
e_thetaStar_jc69 <- function(theta, n) {
    if (n < 2) return(NA_real_)
    a_n <- sum(1 / seq_len(n - 1))
    log_p_ijk <- (lgamma(4 * theta / 3) + lgamma(theta + n)) -
                 (lgamma(4 * theta / 3 + n) + lgamma(theta))
    (3 - 4 * exp(log_p_ijk)) / a_n
}

# calibrated neutral E[D] per (ploidy, miss_pct); see calibrate_neutral_tajimaD.py
neutral_ref <- read_tsv("neutral_tajimaD_reference.tsv", show_col_types = FALSE) |>
    select(ploidy, miss_pct, theoretical_tajimaD = mean_D, n_chrom_eff)

tw_arms <- sim_params |>
    filter(n_populations == 1, str_detect(stats, "thetaw"), str_detect(stats, "tajimaD")) |>
    mutate(
        ploidy = ploidy_chr1,
        miss_pct = case_when(
            str_detect(arm, "miss10") ~ 0.10,
            str_detect(arm, "miss25") ~ 0.25,
            str_detect(arm, "miss50") ~ 0.50,
            str_detect(arm, "miss75") ~ 0.75,
            TRUE                      ~ 0.00
        ),
        theta_nom = 4 * Ne * mu,
# n = gene copies = samples x ploidy
        n_chrom = sample_size * ploidy
    ) |>
    left_join(neutral_ref, by = c("ploidy", "miss_pct")) |>
    mutate(
# genotype missingness drops whole individuals: evaluate at n_eff from the calibration
        n_eff = dplyr::coalesce(n_chrom_eff, n_chrom),
        theoretical_thetaw    = mapply(e_thetaW_jc69, theta_nom, n_eff),
        theoretical_thetaStar = mapply(e_thetaStar_jc69, theta_nom, n_eff)
    )

load_arm <- function(arm_row) {
    f <- file.path("../data/aggregated", paste0(arm_row$arm, ".tsv"))
    if (!file.exists(f)) {
        warning("missing: ", f)
        return(tibble())
    }
    df <- read_tsv(f, show_col_types = FALSE)
    cols <- intersect(names(df), c(
        "thetaw_new", "thetaw_new_multi",
        "tajimaD_new", "tajimaD_new_multi"
    ))
    if (length(cols) == 0) return(tibble())
    df |>
        select(replicate, all_of(cols)) |>
        pivot_longer(all_of(cols), names_to = "col", values_to = "value") |>
        mutate(
            stat      = if_else(str_starts(col, "thetaw"), "thetaw", "tajimaD"),
            estimator = str_remove(col, "^(thetaw|tajimaD)_"),
            arm       = arm_row$arm,
            ploidy    = arm_row$ploidy,
            miss_pct  = arm_row$miss_pct,
# new_multi -> E(s*)/a_n, new -> E(s)/a_n, tajimaD -> calibrated neutral mean
            theoretical = case_when(
                !str_starts(col, "thetaw") ~ arm_row$theoretical_tajimaD,
                str_detect(col, "_multi")  ~ arm_row$theoretical_thetaStar,
                TRUE                       ~ arm_row$theoretical_thetaw
            )
        )
}

all <- bind_rows(lapply(seq_len(nrow(tw_arms)), function(i) load_arm(tw_arms[i, ])))

if (nrow(all) == 0) {
    cat("No aggregated thetaw/tajimaD arm TSVs found yet.\n")
    quit(status = 0)
}

# per-rep values for the Figure 3 violins
per_rep <- all |>
    group_by(stat, ploidy, miss_pct, estimator, replicate) |>
    summarise(value = mean(value, na.rm = TRUE), .groups = "drop")
write_tsv(per_rep, "per_rep_thetaw_tajimaD.tsv")

summary_tbl <- all |>
    group_by(stat, ploidy, miss_pct, estimator) |>
    summarise(
        mean = mean(value, na.rm = TRUE),
        q025 = quantile(value, 0.025, na.rm = TRUE),
        q975 = quantile(value, 0.975, na.rm = TRUE),
        sd_value = sd(value, na.rm = TRUE),
        n_reps   = sum(!is.na(value)),
        theoretical = first(theoretical),
        .groups = "drop"
    ) |>
    mutate(se_mean = sd_value / sqrt(n_reps),
           ci_lo   = mean - 1.96 * se_mean,
           ci_hi   = mean + 1.96 * se_mean)

write_tsv(summary_tbl, "thetaw_tajimaD_summary.tsv")

p <- summary_tbl |>
    ggplot(aes(miss_pct, mean, color = factor(ploidy), shape = estimator)) +
    geom_line(aes(group = interaction(ploidy, estimator))) +
    geom_pointrange(aes(ymin = q025, ymax = q975),
                    position = position_dodge(width = 0.02), size = 0.3) +
    geom_hline(aes(yintercept = theoretical),
               linetype = "dashed", linewidth = 0.4) +
    facet_wrap(~ stat, scales = "free_y", labeller = label_both) +
    scale_x_continuous(labels = scales::percent) +
    scale_color_viridis_d() +
    labs(x = "missingness fraction",
         y = "estimate (mean +/- 95%)",
         title = "Watterson's theta and Tajima's D on polyploid VCFs",
         subtitle = paste(
             "Dashed = finite-sites JC69 expectation (Tajima 1996): E(s*)/a_n for",
             "multiallelic, E(s)/a_n for biallelic; D ~ 0 under the null"),
         color = "ploidy", shape = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position = "top")

ggsave(file.path(fig_dir, "07_thetaw_tajimaD.pdf"), p, width = 9, height = 6)

cat("Wrote analysis/thetaw_tajimaD_summary.tsv and figs/07_thetaw_tajimaD.pdf\n")
