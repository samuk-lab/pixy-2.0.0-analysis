#!/usr/bin/env Rscript
# dxy + hudson FST bias across theta for the 2-pop dxy_*_theta* arms
# -> dxy_fst_theta_summary.tsv (one row per arm, ploidy, theta, stat, estimator) + figs/11_dxy_fst_theta.pdf
# derivation of the finite-sites FST expectation: finite_sites_fst_derivation.md

suppressPackageStartupMessages({
    library(tidyverse)
})

fig_dir <- "figs"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

sim_params <- read_tsv("../config/sim_params.tsv", show_col_types = FALSE)

# Figure 4 reports 2n and 8n only
FIG4_PLOIDIES <- c("diploid", "octoploid")

theta_arms <- sim_params |>
    filter(str_detect(arm, "^dxy_.*_theta")) |>
    mutate(
        ploidy = case_when(
            str_detect(arm, "_dip_") ~ "diploid",
            str_detect(arm, "_tet_") ~ "tetraploid",
            str_detect(arm, "_hex_") ~ "hexaploid",
            str_detect(arm, "_oct_") ~ "octoploid"
        ),
        theta_nominal = case_when(
            str_detect(arm, "theta005") ~ 0.005,
            str_detect(arm, "theta010") ~ 0.010,
            str_detect(arm, "theta025") ~ 0.025,
            str_detect(arm, "theta050") ~ 0.050,
            str_detect(arm, "theta100") ~ 0.100
        ),
        theta_nom        = 4 * Ne * mu,
        theoretical_dxy  = (3/4) * (1 - exp(-8 * mu * split_time / 3) /
                                        (1 + (8/3) * theta_nom)),
        fst_tau          = split_time / (2 * Ne),
        fst_alpha        = 2,
# alpha = Ne_anc/Ne = 2: vcfsim doubles the ancestral pop (hence 8/3 in E[dxy])
# infinite-sites (Slatkin 1991) -> BIALLELIC estimator
        theoretical_fst_infinite = (fst_tau + (fst_alpha - 1) *
                                      (1 - exp(-fst_tau))) /
                                   (fst_tau + fst_alpha),
        # finite-sites (JC69) -> MULTIALLELIC estimator
        # as theta -> 0 this converges to theoretical_fst_infinite
        fs_k             = 1 + (4/3) * theta_nom,
        fs_L_dxy         = exp(-(4/3) * theta_nom * fst_tau) /
                           (1 + fst_alpha * (4/3) * theta_nom),
        fs_L_pi_w        = (1 - exp(-fst_tau * fs_k)) / fs_k +
                           exp(-fst_tau * fs_k) /
                           (1 + fst_alpha * (4/3) * theta_nom),
        theoretical_fst_finite   = 1 - (1 - fs_L_pi_w) / (1 - fs_L_dxy)
    ) |>
    filter(ploidy %in% FIG4_PLOIDIES)

load_arm <- function(arm_row) {
    f <- file.path("../data/aggregated", paste0(arm_row$arm, ".tsv"))
    if (!file.exists(f)) {
        warning("missing: ", f)
        return(tibble())
    }
    df <- read_tsv(f, show_col_types = FALSE)

    dxy_cols <- intersect(names(df),
                          c("dxy_new", "dxy_new_multi"))
    fst_cols <- intersect(names(df),
                          c("fst_hudson_new", "fst_hudson_new_multi"))

    out <- list()

    if (length(dxy_cols) > 0) {
        out$dxy <- df |>
            select(replicate, all_of(dxy_cols)) |>
            pivot_longer(all_of(dxy_cols),
                         names_to = "estimator", values_to = "value") |>
            mutate(
                estimator     = str_remove(estimator, "^dxy_"),
                stat          = "dxy",
                arm           = arm_row$arm,
                ploidy        = arm_row$ploidy,
                theta_nominal = arm_row$theta_nominal,
                theoretical   = arm_row$theoretical_dxy
            )
    }

# fst: ratio of sums within each rep (mean of window FSTs is Jensen-biased)
    pool_fst <- function(estimator_suffix) {
        num_col <- paste0("fst_hudson_num_", estimator_suffix)
        den_col <- paste0("fst_hudson_den_", estimator_suffix)
        if (!(num_col %in% names(df) && den_col %in% names(df))) return(NULL)
        df |>
            select(replicate,
                   num = all_of(num_col),
                   den = all_of(den_col)) |>
            filter(!is.na(num), !is.na(den)) |>
            group_by(replicate) |>
            summarise(
                num_total = sum(num),
                den_total = sum(den),
                value     = num_total / den_total,
                .groups   = "drop"
            ) |>
            mutate(estimator = estimator_suffix)
    }

    fst_pooled <- bind_rows(
        pool_fst("new"),
        pool_fst("new_multi"),
        pool_fst("new_multi_fstbi")
    )

# expectation per estimator: new_multi -> finite-sites; new, new_multi_fstbi -> infinite-sites
    if (nrow(fst_pooled) > 0) {
        out$fst <- fst_pooled |>
            mutate(
                stat          = "fst_hudson",
                arm           = arm_row$arm,
                ploidy        = arm_row$ploidy,
                theta_nominal = arm_row$theta_nominal,
                theoretical   = if_else(
                    estimator == "new_multi",
                    arm_row$theoretical_fst_finite,
                    arm_row$theoretical_fst_infinite
                )
            )
    }

    bind_rows(out)
}

all <- bind_rows(lapply(seq_len(nrow(theta_arms)),
                        function(i) load_arm(theta_arms[i, ])))

if (nrow(all) == 0) {
    cat("No aggregated theta-arm TSVs found yet. Run the dxy_*_theta arms first.\n")
    quit(status = 0)
}

# fst mean = grand ratio of sums across reps; quantiles from per-rep values
mean_dxy <- all |>
    filter(stat == "dxy") |>
    group_by(arm, ploidy, theta_nominal, stat, estimator) |>
    summarise(mean = mean(value, na.rm = TRUE), .groups = "drop")

mean_fst <- all |>
    filter(stat == "fst_hudson") |>
    group_by(arm, ploidy, theta_nominal, stat, estimator) |>
    summarise(mean = sum(num_total, na.rm = TRUE) /
                     sum(den_total, na.rm = TRUE),
              .groups = "drop")

summary_tbl <- all |>
    group_by(arm, ploidy, theta_nominal, stat, estimator) |>
    summarise(
        q025        = quantile(value, 0.025, na.rm = TRUE),
        q975        = quantile(value, 0.975, na.rm = TRUE),
        theoretical = first(theoretical),
        .groups     = "drop"
    ) |>
    left_join(bind_rows(mean_dxy, mean_fst),
              by = c("arm", "ploidy", "theta_nominal", "stat", "estimator")) |>
    relocate(mean, .before = q025) |>
    mutate(
        bias     = mean - theoretical,
        bias_pct = 100 * bias / theoretical
    )

write_tsv(summary_tbl, "dxy_fst_theta_summary.tsv")

p <- summary_tbl |>
    ggplot(aes(theta_nominal, bias_pct,
               color = estimator, linetype = ploidy, shape = ploidy)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
    geom_line() +
    geom_pointrange(aes(ymin = 100 * (q025 - theoretical) / theoretical,
                        ymax = 100 * (q975 - theoretical) / theoretical),
                    position = position_dodge(width = 0.005), size = 0.3) +
    facet_wrap(~ stat, scales = "free_y") +
    scale_x_log10() +
    scale_color_brewer(palette = "Dark2") +
    labs(x = expression(theta == 4 * N[e] * mu ~ "(log scale)"),
         y = "bias relative to theory (%)",
         title = "Bias of dxy and Hudson FST vs theta",
         subtitle = "biallelic-only `new` vs multiallelic-aware `new_multi`",
         color = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position = "top")

ggsave(file.path(fig_dir, "11_dxy_fst_theta.pdf"), p, width = 9, height = 5)

cat("Wrote analysis/dxy_fst_theta_summary.tsv and figs/11_dxy_fst_theta.pdf\n")
