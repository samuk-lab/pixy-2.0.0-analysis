#!/usr/bin/env Rscript
# Tajima's D on pooled dispersed loci (Supplementary Note 3, Figure S5c)
#   -> pooled_d_summary.tsv, pooled_d_per_locus.tsv, figs/pooled_d.pdf
# arms from config/pooled_d_arms.tsv; sd(D) across neutral replicates is 1 if Tajima's V(d) holds

suppressPackageStartupMessages({
    library(tidyverse)
})

fig_dir <- "figs"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

POOLED_DIR <- "../data/pooled_d"
N_IND      <- 10     # diploid samples
PLOIDY     <- 2
N_CHROM    <- N_IND * PLOIDY
A_N        <- sum(1 / seq_len(N_CHROM - 1))   # a_1 in Tajima's notation
NOMINAL    <- 0.05   # the type-I error a user applying +/-1.96 believes they have

arm_levels <- c("dispersed", "contiguous", "contiguous_rec")

# ---------------------------------------------------------------- load

files <- list.files(POOLED_DIR, pattern = "^task_[0-9]+\\.tajima_d\\.tsv$",
                    full.names = TRUE)
if (length(files) == 0) {
    cat("No pooled_d output found. Run 07_pooled_d.sbatch first.\n")
    quit(status = 0)
}

d_raw <- files |>
    map(read_tsv, show_col_types = FALSE, progress = FALSE,
        col_types = cols(arm = col_character(), seed = col_integer(),
                         scale = col_character(), mode = col_character(),
                         .default = col_guess())) |>
    list_rbind()

cat("loaded", length(files), "task files,", nrow(d_raw), "rows\n")

d <- d_raw |>
    filter(!is.na(tajima_d), is.finite(tajima_d)) |>
    mutate(
        arm  = factor(arm, levels = arm_levels),
        # S is recoverable from pixy's raw columns: raw_watterson_theta = S / a_1
        n_seg = raw_watterson_theta * A_N,
        d_num = raw_pi - raw_watterson_theta
    )

# ---------------------------------------------------------------- pooled: the test

# one D per replicate at the pooled scale
pooled <- d |> filter(scale == "pooled")

summary_tbl <- pooled |>
    group_by(arm, scale, mode) |>
    summarise(
        n_reps       = n(),
        mean_D       = mean(tajima_d),
        sd_D         = sd(tajima_d),
        q025_D       = quantile(tajima_d, 0.025),
        q975_D       = quantile(tajima_d, 0.975),
        # Tajima's V(d) implies sd(D) = 1; this is how far off that is
        var_ratio    = sd_D^2,
        type1_196    = mean(abs(tajima_d) > 1.96),
        type1_2      = mean(abs(tajima_d) > 2),
        mean_sites   = mean(no_sites),
        mean_S       = mean(n_seg),
        mean_stdev   = mean(tajima_d_stdev),
        .groups      = "drop"
    ) |>
    mutate(
        # power cost: the nominal 5% test is actually running at this rate
        type1_ratio = type1_196 / NOMINAL,
        # the critical value that WOULD give 5% two-sided here
        crit_emp_025 = NA_real_,
        crit_emp_975 = NA_real_
    )

# empirical critical values, for the recommendation text
emp_crit <- pooled |>
    group_by(arm, scale, mode) |>
    summarise(crit_emp_025 = quantile(tajima_d, 0.025),
              crit_emp_975 = quantile(tajima_d, 0.975), .groups = "drop")

summary_tbl <- summary_tbl |>
    select(-crit_emp_025, -crit_emp_975) |>
    left_join(emp_crit, by = c("arm", "scale", "mode"))

# ---------------------------------------------------------------- per locus

# per locus: sd_within across loci in one replicate, sd_across of the per-replicate mean D
per_locus <- d |> filter(scale == "per_locus")

per_locus_within <- per_locus |>
    group_by(arm, mode, seed) |>
    summarise(n_loci = n(), mean_D_rep = mean(tajima_d),
              sd_D_within = sd(tajima_d), .groups = "drop")

per_locus_tbl <- per_locus_within |>
    group_by(arm, mode) |>
    summarise(
        n_reps          = n(),
        mean_n_loci     = mean(n_loci),
        mean_D          = mean(mean_D_rep),
        sd_D_within     = mean(sd_D_within, na.rm = TRUE),
        sd_D_across     = sd(mean_D_rep),
        q025_mean_D     = quantile(mean_D_rep, 0.025),
        q975_mean_D     = quantile(mean_D_rep, 0.975),
        .groups         = "drop"
    )

# single-locus D pooled over every locus and replicate: the per-locus null
per_locus_single <- per_locus |>
    group_by(arm, mode) |>
    summarise(n_locus_windows = n(),
              mean_D   = mean(tajima_d),
              sd_D     = sd(tajima_d),
              q025_D   = quantile(tajima_d, 0.025),
              q975_D   = quantile(tajima_d, 0.975),
              type1_196 = mean(abs(tajima_d) > 1.96),
              mean_sites = mean(no_sites),
              mean_S     = mean(n_seg),
              .groups  = "drop") |>
    mutate(scale = "per_locus_single", .before = mean_D)

write_tsv(summary_tbl, "pooled_d_summary.tsv")
write_tsv(per_locus_tbl, "pooled_d_per_locus.tsv")
write_tsv(per_locus_single, "pooled_d_per_locus_single.tsv")

# ---------------------------------------------------------------- figure

plot_df <- bind_rows(
    pooled |> select(arm, mode, tajima_d) |> mutate(scale = "pooled across loci"),
    per_locus |> select(arm, mode, tajima_d) |> mutate(scale = "per locus")
) |>
    mutate(scale = factor(scale, levels = c("per locus", "pooled across loci")),
           arm_lab = factor(arm, levels = arm_levels,
                            labels = c("dispersed\n(50 loci, r = mu)",
                                       "contiguous\n(r = 0)",
                                       "contiguous\n(r = mu)")))

sd_labels <- bind_rows(
    summary_tbl |> transmute(arm, mode, scale = "pooled across loci", sd_D),
    per_locus_single |> transmute(arm, mode, scale = "per locus", sd_D)
) |>
    mutate(scale = factor(scale, levels = c("per locus", "pooled across loci")),
           arm_lab = factor(arm, levels = arm_levels,
                            labels = c("dispersed\n(50 loci, r = mu)",
                                       "contiguous\n(r = 0)",
                                       "contiguous\n(r = mu)")),
           lab = paste0("sd(D) = ", sprintf("%.2f", sd_D)))

p <- ggplot(plot_df |> filter(mode == "multi"), aes(tajima_d)) +
    geom_histogram(aes(y = after_stat(density)),
                   bins = 60, fill = "grey75", colour = NA) +
    # the null a tabulated critical value assumes: unit variance, centred at 0
    stat_function(fun = dnorm, args = list(mean = 0, sd = 1),
                  linewidth = 0.5, linetype = "41", colour = "black") +
    geom_vline(xintercept = c(-1.96, 1.96), linewidth = 0.3,
               colour = "grey30", linetype = "dotted") +
    geom_text(data = sd_labels |> filter(mode == "multi"),
              aes(x = -Inf, y = Inf, label = lab),
              hjust = -0.1, vjust = 1.5, size = 2.8, inherit.aes = FALSE) +
    facet_grid(arm_lab ~ scale, scales = "free_y") +
    labs(x = "Tajima's D", y = "density",
         title = "Tajima's D is standardised by a single-locus variance",
         subtitle = paste("Dashed: the unit-variance null that tabulated critical",
                          "values assume. Dotted: +/-1.96.",
                          "\nMultiallelic estimator; 1,000 replicates, 10 diploids,",
                          "pixy 2.2.3.")) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank())

ggsave(file.path(fig_dir, "pooled_d.pdf"), p, width = 7, height = 7)

# ---------------------------------------------------------------- console report

cat("\nWrote pooled_d_summary.tsv, pooled_d_per_locus.tsv,",
    "pooled_d_per_locus_single.tsv,\n      figs/pooled_d.pdf\n\n")

cat("POOLED scale -- sd(D) is 1 if Tajima's variance is calibrated:\n")
summary_tbl |>
    transmute(arm, mode, n_reps,
              mean_D = round(mean_D, 3),
              sd_D = round(sd_D, 3),
              var_ratio = round(var_ratio, 3),
              `type1_@1.96` = round(type1_196, 4),
              emp_95_CI = paste0("[", round(crit_emp_025, 2), ", ",
                                 round(crit_emp_975, 2), "]")) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\nPER-LOCUS scale -- single-locus D, the recommended unit:\n")
per_locus_single |>
    transmute(arm, mode, n_locus_windows,
              mean_D = round(mean_D, 3), sd_D = round(sd_D, 3),
              `type1_@1.96` = round(type1_196, 4),
              mean_S = round(mean_S, 1)) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\nPER-LOCUS summarised per replicate (what we recommend reporting):\n")
per_locus_tbl |>
    transmute(arm, mode, n_reps, mean_n_loci,
              mean_D = round(mean_D, 3),
              sd_within_rep = round(sd_D_within, 3),
              sd_of_rep_means = round(sd_D_across, 3)) |>
    as.data.frame() |>
    print(row.names = FALSE)
