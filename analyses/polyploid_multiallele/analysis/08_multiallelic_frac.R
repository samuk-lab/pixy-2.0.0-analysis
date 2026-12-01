#!/usr/bin/env Rscript
# bias of biallelic-only vs multiallelic-aware pi across theta = 4*Ne*mu
# reads data/aggregated/pi_*_1pop_theta*.tsv -> multiallelic_frac_summary.tsv + figs/08_multiallelic_frac.pdf

suppressPackageStartupMessages({
    library(tidyverse)
})

fig_dir <- "figs"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

sim_params <- read_tsv("../config/sim_params.tsv", show_col_types = FALSE)

# Figure 4 reports 2n and 8n only
FIG4_PLOIDIES <- c("diploid", "octoploid")

# anchor on ^pi_.*_1pop: dxy_*_2pop_theta* arms also carry (within-pop) pi
theta_arms <- sim_params |>
    filter(str_detect(arm, "^pi_.*_1pop_theta")) |>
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
        theta_nom      = 4 * Ne * mu,
        theoretical_pi = theta_nom / (1 + (4/3) * theta_nom)
    ) |>
    filter(ploidy %in% FIG4_PLOIDIES)

load_arm <- function(arm_row) {
    f <- file.path("../data/aggregated", paste0(arm_row$arm, ".tsv"))
    if (!file.exists(f)) {
        warning("missing: ", f)
        return(tibble())
    }
    df <- read_tsv(f, show_col_types = FALSE)
    cols <- intersect(names(df), c("pi_new", "pi_new_multi", "pi_old", "pi_vcftools"))
    if (length(cols) == 0) return(tibble())
    df |>
        select(replicate, all_of(cols)) |>
        pivot_longer(all_of(cols), names_to = "estimator", values_to = "value") |>
        mutate(
            estimator     = str_remove(estimator, "^pi_"),
            arm           = arm_row$arm,
            ploidy        = arm_row$ploidy,
            theta_nominal = arm_row$theta_nominal,
            theoretical   = arm_row$theoretical_pi
        )
}

all <- bind_rows(lapply(seq_len(nrow(theta_arms)), function(i) load_arm(theta_arms[i, ])))

if (nrow(all) == 0) {
    cat("No aggregated theta-arm TSVs found yet.\n")
    quit(status = 0)
}

summary_tbl <- all |>
    group_by(arm, ploidy, theta_nominal, estimator) |>
    summarise(
        mean   = mean(value, na.rm = TRUE),
        q025   = quantile(value, 0.025, na.rm = TRUE),
        q975   = quantile(value, 0.975, na.rm = TRUE),
        theoretical = first(theoretical),
        .groups = "drop"
    ) |>
    mutate(
        bias        = mean - theoretical,
        bias_pct    = 100 * bias / theoretical
    )

# guard against a second arm matching the filter
stopifnot(
    nrow(summary_tbl) ==
        nrow(distinct(summary_tbl, ploidy, theta_nominal, estimator))
)

write_tsv(summary_tbl, "multiallelic_frac_summary.tsv")

p <- summary_tbl |>
    ggplot(aes(theta_nominal, bias_pct, color = estimator, linetype = ploidy, shape = ploidy)) +
    geom_line() +
    geom_pointrange(aes(ymin = 100 * (q025 - theoretical) / theoretical,
                        ymax = 100 * (q975 - theoretical) / theoretical),
                    position = position_dodge(width = 0.005), size = 0.3) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
    scale_x_log10() +
    scale_color_brewer(palette = "Dark2") +
    labs(x = expression(theta == 4 * N[e] * mu ~ "(log scale)"),
         y = "bias relative to theory (%)",
         title = "Bias of pi vs theta (multiallelic site fraction proxy)",
         subtitle = paste("biallelic-only `new` should drift below zero as theta increases;",
                          "`new_multi` should track zero"),
         color = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position = "top")

ggsave(file.path(fig_dir, "08_multiallelic_frac.pdf"), p, width = 8, height = 5)

cat("Wrote analysis/multiallelic_frac_summary.tsv and figs/08_multiallelic_frac.pdf\n")
