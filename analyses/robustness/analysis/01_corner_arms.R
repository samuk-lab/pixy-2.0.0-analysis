#!/usr/bin/env Rscript
# theta x missingness corner simulations (Figure S3, Table S5)
#   -> corner_summary.tsv, corner_bias_table.tsv (Table S5), per_rep_corner.tsv, figs/S3_corner_probe.pdf
# estimator names: `new` = biallelic, `new_multi` = multiallelic

suppressPackageStartupMessages({
    library(tidyverse)
})

fig_dir <- "figs"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

MOD_AGG  <- "../data/aggregated"
POLY_AGG <- "../../polyploid_multiallele/data/aggregated"
POLY_CFG <- "../../polyploid_multiallele/config/sim_params.tsv"
ALPHA    <- 2          # Ne_anc / Ne, the vcfsim ancestor
N_IND    <- 10         # diploid-equivalent samples per population

# ---------------------------------------------------------------- expectations

# 2-pop within-pi uses the split-model Laplace transform (fs_L_pi_w in 11_dxy_fst_theta_sweep.R)
e_pi <- function(theta) theta / (1 + (4 / 3) * theta)

e_pi_within_2pop <- function(theta, tau, alpha = ALPHA) {
    beta <- (4 / 3) * theta
    k    <- 1 + beta
    L    <- (1 - exp(-tau * k)) / k + exp(-tau * k) / (1 + alpha * beta)
    (3 / 4) * (1 - L)
}

e_dxy <- function(theta, mu, split_time) {
    (3 / 4) * (1 - exp(-8 * mu * split_time / 3) / (1 + (8 / 3) * theta))
}

e_fst_hudson <- function(tau, alpha = ALPHA) {
    (tau + (alpha - 1) * (1 - exp(-tau))) / (tau + alpha)
}

# JC69 site-count estimator: E[theta_W] = (1 - P(monomorphic)) / a_n
e_thetaW_jc69 <- function(theta, n) {
    if (is.na(n) || n < 2) return(NA_real_)
    a_n <- sum(1 / seq_len(n - 1))
    log_p_mono <- log(4) +
        (lgamma(theta / 3 + n)     - lgamma(theta / 3)) -
        (lgamma(4 * theta / 3 + n) - lgamma(4 * theta / 3))
    (1 - exp(log_p_mono)) / a_n
}

# JC69 mutation-count estimator, Tajima (1996) Eq 15: E(s*) = 3 - 4 p_ijk
e_thetaStar_jc69 <- function(theta, n) {
    if (is.na(n) || n < 2) return(NA_real_)
    a_n <- sum(1 / seq_len(n - 1))
    log_p_ijk <- (lgamma(4 * theta / 3) + lgamma(theta + n)) -
                 (lgamma(4 * theta / 3 + n) + lgamma(theta))
    (3 - 4 * exp(log_p_ijk)) / a_n
}

# vcfsim masks whole individuals, so per-site n is a constant (n_ind - k_ind) * ploidy
n_chrom_eff <- function(ploidy, pct_geno, n_ind = N_IND) {
    (n_ind - round((pct_geno / 100) * n_ind)) * ploidy
}

# ---------------------------------------------------------------- arm tables

parse_arm <- function(df) {
    df |>
        mutate(
            ploidy    = ploidy_chr1,
            theta_nom = 4 * Ne * mu,
            # label from the arm name, so 0.005001 and 0.005 land in one cell
            theta_lab = case_when(
                str_detect(arm, "theta005") ~ 0.005,
                str_detect(arm, "theta025") ~ 0.025,
                str_detect(arm, "theta100") ~ 0.100,
                TRUE                        ~ NA_real_
            ),
            miss_pct = case_when(
                str_detect(arm, "miss00") ~ 0.00,
                str_detect(arm, "miss25") ~ 0.25,
                str_detect(arm, "miss75") ~ 0.75,
                TRUE                      ~ 0.00
            ),
            tau   = if_else(!is.na(split_time), split_time / (2 * Ne), NA_real_),
            n_eff = n_chrom_eff(ploidy, percent_missing_genotypes)
        )
}

new_arms <- read_tsv("../config/sim_params.tsv", show_col_types = FALSE) |>
    parse_arm() |>
    mutate(source = "corner", agg_dir = MOD_AGG)

# the figure 4 two-population theta arms are the 0% row for the 2-pop cells
base_arms <- read_tsv(POLY_CFG, show_col_types = FALSE) |>
    filter(arm %in% c(
        paste0("dxy_dip_2pop_theta", c("005", "025", "100")),
        paste0("dxy_oct_2pop_theta", c("005", "025", "100"))
    )) |>
    parse_arm() |>
    mutate(source = "theta_series", agg_dir = POLY_AGG)

arms <- bind_rows(new_arms, base_arms) |>
    filter(!is.na(theta_lab)) |>
    mutate(config = if_else(n_populations == 1, "1pop", "2pop"))

stopifnot(nrow(arms) == 36)   # 30 corner arms + 6 figure 4 0% rows

# ---------------------------------------------------------------- loader

# long table of per-window values; one row per (window, stat, estimator)
load_arm <- function(a) {
    f <- file.path(a$agg_dir, paste0(a$arm, ".tsv"))
    if (!file.exists(f)) {
        warning("missing aggregated arm: ", f, call. = FALSE)
        return(tibble())
    }
    df <- read_tsv(f, show_col_types = FALSE, progress = FALSE)
    out <- list()

    grab <- function(prefix, stat) {
        cols <- intersect(names(df), paste0(prefix, "_", c("new", "new_multi")))
        if (length(cols) == 0) return(NULL)
        df |>
            select(replicate, all_of(cols)) |>
            pivot_longer(all_of(cols), names_to = "estimator", values_to = "value") |>
            mutate(estimator = str_remove(estimator, paste0("^", prefix, "_")),
                   stat = stat)
    }

    out$pi      <- grab("pi", "pi")
    out$dxy     <- grab("dxy", "dxy")
    out$thetaw  <- grab("thetaw", "thetaw")
    out$tajimaD <- grab("tajimaD", "tajimaD")

    # Hudson FST: ratio of sums within a replicate, never a mean of window ratios
    pool_fst <- function(suffix) {
        num <- paste0("fst_hudson_num_", suffix); den <- paste0("fst_hudson_den_", suffix)
        if (!all(c(num, den) %in% names(df))) return(NULL)
        df |>
            select(replicate, num = all_of(num), den = all_of(den)) |>
            filter(!is.na(num), !is.na(den)) |>
            group_by(replicate) |>
            summarise(num_total = sum(num), den_total = sum(den),
                      value = num_total / den_total, .groups = "drop") |>
            mutate(estimator = suffix, stat = "fst_hudson")
    }
    out$fst <- bind_rows(pool_fst("new"), pool_fst("new_multi"))

    bind_rows(out) |>
        mutate(arm = a$arm, ploidy = a$ploidy, theta_lab = a$theta_lab,
               miss_pct = a$miss_pct, config = a$config, source = a$source)
}

all <- bind_rows(lapply(seq_len(nrow(arms)), function(i) load_arm(arms[i, ])))

if (nrow(all) == 0) {
    cat("No aggregated corner arms found. Run ./01_theta_miss_submit.sh first.\n")
    quit(status = 0)
}

# ---------------------------------------------------------------- expectations per cell

tajimaD_ref_file <- "neutral_tajimaD_corner_reference.tsv"
tajimaD_ref <- if (file.exists(tajimaD_ref_file)) {
    read_tsv(tajimaD_ref_file, show_col_types = FALSE) |>
        select(ploidy, miss_pct, theta_lab, theoretical_tajimaD = mean_D)
} else {
    warning("no ", tajimaD_ref_file, " yet -- Tajima's D expectations left NA. ",
            "Run 01b_calibrate_corner.sbatch.", call. = FALSE)
    tibble(ploidy = numeric(), miss_pct = numeric(),
           theta_lab = numeric(), theoretical_tajimaD = numeric())
}

cell_expect <- arms |>
    distinct(ploidy, theta_lab, miss_pct, config, theta_nom, mu, split_time, tau, n_eff) |>
    rowwise() |>
    mutate(
        # pi's estimand depends on the configuration, not just on theta
        exp_pi         = if (config == "2pop") e_pi_within_2pop(theta_nom, tau)
                         else e_pi(theta_nom),
        exp_dxy        = if (is.na(split_time)) NA_real_ else e_dxy(theta_nom, mu, split_time),
        exp_fst_hudson = if (is.na(tau)) NA_real_ else e_fst_hudson(tau),
        exp_thetaw_bi  = e_thetaW_jc69(theta_nom, n_eff),
        exp_thetaw_mul = e_thetaStar_jc69(theta_nom, n_eff)
    ) |>
    ungroup() |>
    left_join(tajimaD_ref, by = c("ploidy", "miss_pct", "theta_lab"))

# ---------------------------------------------------------------- summaries

# per-replicate value: mean over the 10 windows (fst_hudson is already one per replicate)
per_rep <- all |>
    group_by(stat, ploidy, theta_lab, miss_pct, config, estimator, source, replicate) |>
    summarise(value = mean(value, na.rm = TRUE), .groups = "drop")

write_tsv(per_rep, "per_rep_corner.tsv")

# central estimate: window mean, or grand ratio of sums for Hudson FST
mean_direct <- all |>
    filter(stat != "fst_hudson") |>
    group_by(stat, ploidy, theta_lab, miss_pct, config, estimator) |>
    summarise(mean = mean(value, na.rm = TRUE), n_windows = n(), .groups = "drop")

mean_fst <- all |>
    filter(stat == "fst_hudson") |>
    group_by(stat, ploidy, theta_lab, miss_pct, config, estimator) |>
    summarise(mean = sum(num_total, na.rm = TRUE) / sum(den_total, na.rm = TRUE),
              n_windows = n(), .groups = "drop")

spread_windows <- all |>
    group_by(stat, ploidy, theta_lab, miss_pct, config, estimator) |>
    summarise(q025 = quantile(value, 0.025, na.rm = TRUE),
              q975 = quantile(value, 0.975, na.rm = TRUE),
              sd_value = sd(value, na.rm = TRUE),
              n_rows   = sum(!is.na(value)),
              .groups  = "drop") |>
    mutate(se_mean_windows = sd_value / sqrt(n_rows))

# MCSE across replicates, not window rows (windows within a replicate are correlated)
mcse_tbl <- per_rep |>
    group_by(stat, ploidy, theta_lab, miss_pct, config, estimator) |>
    summarise(sd_reps = sd(value, na.rm = TRUE),
              n_reps  = sum(!is.na(value)),
              source  = first(source),
              .groups = "drop") |>
    mutate(mcse = sd_reps / sqrt(n_reps))

summary_tbl <- bind_rows(mean_direct, mean_fst) |>
    left_join(spread_windows,
              by = c("stat", "ploidy", "theta_lab", "miss_pct", "config", "estimator")) |>
    left_join(mcse_tbl,
              by = c("stat", "ploidy", "theta_lab", "miss_pct", "config", "estimator")) |>
    left_join(cell_expect, by = c("ploidy", "theta_lab", "miss_pct", "config")) |>
    mutate(
        # theta_W: multiallelic -> E(s*)/a_n, biallelic -> E(s)/a_n
        theoretical = case_when(
            stat == "pi"         ~ exp_pi,
            stat == "dxy"        ~ exp_dxy,
            # FST: multiallelic targets finite-sites 1 - E[pi_w]/E[dxy], biallelic the coalescent value
            stat == "fst_hudson" & estimator == "new_multi" ~ 1 - exp_pi / exp_dxy,
            stat == "fst_hudson" ~ exp_fst_hudson,
            stat == "tajimaD"    ~ theoretical_tajimaD,
            stat == "thetaw" & estimator == "new_multi" ~ exp_thetaw_mul,
            stat == "thetaw"     ~ exp_thetaw_bi,
            TRUE                 ~ NA_real_
        ),
        bias     = mean - theoretical,
        # Tajima's D is already centred near zero, so a ratio is meaningless there
        rel_bias_pct = if_else(stat == "tajimaD", NA_real_, 100 * bias / theoretical),
        ci_lo    = mean - 1.96 * mcse,
        ci_hi    = mean + 1.96 * mcse,
        covers_expectation = !is.na(theoretical) & theoretical >= ci_lo & theoretical <= ci_hi
    ) |>
    select(stat, config, ploidy, theta_nominal = theta_lab, miss_pct, estimator,
           mean, theoretical, bias, rel_bias_pct, mcse, ci_lo, ci_hi,
           covers_expectation, sd_reps, n_reps, sd_value, se_mean_windows,
           q025, q975, n_windows, source) |>
    arrange(stat, config, ploidy, theta_nominal, miss_pct, estimator)

write_tsv(summary_tbl, "corner_summary.tsv")

# Table S5: bias and MCSE, one line per cell
bias_table <- summary_tbl |>
    filter(!is.na(theoretical)) |>
    transmute(stat, ploidy, theta_nominal, miss_pct, estimator,
              mean = signif(mean, 6),
              expected = signif(theoretical, 6),
              bias = signif(bias, 4),
              rel_bias_pct = round(rel_bias_pct, 3),
              mcse = signif(mcse, 3),
              n_reps,
              covers_expectation)

write_tsv(bias_table, "corner_bias_table.tsv")

# ---------------------------------------------------------------- Figure S3

plot_df <- summary_tbl |>
    filter(!is.na(theoretical), stat != "tajimaD") |>
    mutate(
        # pi has a different estimand per configuration
        stat_key = if_else(stat == "pi", paste0("pi_", config), stat),
        stat_lab = factor(
            stat_key,
            levels = c("pi_1pop", "pi_2pop", "dxy", "thetaw", "fst_hudson"),
            labels = c("pi~(one~population)", "pi[within]~(two~populations)",
                       "d[XY]", "theta[W]", "F[ST]~(Hudson)")
        ),
        ploidy_lab = factor(paste0(ploidy, "n"), levels = c("2n", "8n")),
        miss_lab = factor(scales::percent(miss_pct, accuracy = 1),
                          levels = c("0%", "25%", "75%"))
    )

p <- ggplot(plot_df, aes(theta_nominal, rel_bias_pct,
                         colour = miss_lab, shape = estimator)) +
    geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey30") +
    geom_line(aes(group = interaction(miss_lab, estimator)), linewidth = 0.5) +
    geom_point(size = 1.8) +
    facet_grid(stat_lab ~ ploidy_lab, scales = "free_y",
               labeller = labeller(stat_lab = label_parsed)) +
    scale_x_log10(breaks = c(0.005, 0.025, 0.100),
                  labels = c("0.005", "0.025", "0.100")) +
    scale_colour_viridis_d(end = 0.85, direction = -1) +
    labs(x = expression(theta == 4 * N[e] * mu),
         y = "relative bias (%)",
         colour = "missing data", shape = "estimator",
         title = "Estimator bias at the corners of the theta x missingness plane",
         subtitle = paste("30 arms x 2,000 replicates, pixy 2.2.3.",
                          "0% row: _miss00 arms (1 pop) and the figure 4",
                          "theta arms (2 pop).")) +
    theme_bw(base_size = 10) +
    theme(legend.position = "top", legend.box = "vertical",
          panel.grid.minor = element_blank())

ggsave(file.path(fig_dir, "S3_corner_probe.pdf"), p, width = 7.5, height = 8)

# ---------------------------------------------------------------- console report

cat("\nWrote corner_summary.tsv, corner_bias_table.tsv, per_rep_corner.tsv,\n",
    "      figs/S3_corner_probe.pdf\n\n", sep = "")

cat("cells:", nrow(summary_tbl), " arms loaded:", n_distinct(all$arm), "\n")
cat("replicates per cell: ",
    paste(sort(unique(summary_tbl$n_reps)), collapse = ", "), "\n\n", sep = "")

cat("worst relative bias by stat and estimator (multiallelic estimator, |rel bias|):\n")
summary_tbl |>
    filter(!is.na(rel_bias_pct), estimator == "new_multi") |>
    group_by(stat) |>
    slice_max(abs(rel_bias_pct), n = 1) |>
    ungroup() |>
    transmute(stat, ploidy, theta_nominal, miss_pct,
              rel_bias_pct = round(rel_bias_pct, 2), mcse = signif(mcse, 2)) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\ncells whose 95% Monte Carlo interval misses the expectation:\n")
miss_cover <- summary_tbl |>
    filter(!is.na(theoretical), !covers_expectation) |>
    transmute(stat, ploidy, theta_nominal, miss_pct, estimator,
              rel_bias_pct = round(rel_bias_pct, 3), mcse = signif(mcse, 2))
if (nrow(miss_cover) == 0) {
    cat("  none\n")
} else {
    print(as.data.frame(miss_cover), row.names = FALSE)
}

if (!file.exists(tajimaD_ref_file)) {
    cat("\nNOTE: Tajima's D rows carry no expectation yet. Run",
        "01b_calibrate_corner.sbatch,\n      then re-run this script.\n")
}
