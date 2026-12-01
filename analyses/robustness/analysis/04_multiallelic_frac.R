#!/usr/bin/env Rscript
# observed vs expected multiallelic fraction at the empirical sample sizes (Supplementary Note 2)
#   -> multiallelic_frac_observed.tsv, multiallelic_frac_curve.tsv, figs/multiallelic_frac.pdf
# expected: Tajima (1996) JC69, constant rate (a lower bound); observed: multi minus biallelic no_var_sites

suppressPackageStartupMessages({
    library(tidyverse)
})

fig_dir <- "figs"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

ARMS       <- c("anopheles", "arenosa")
HUMAN_THETA <- 0.001      # for the contrast in the figure only

species_lab <- c(anopheles = "Anopheles gambiae", arenosa = "Arabidopsis arenosa")

arms_cfg <- read_tsv("../../empirical-tests/config/arms.tsv", show_col_types = FALSE) |>
    select(arm = arm_id, ploidy, n_per_pop)

# ---------------------------------------------------------------- expectation

# log of the rising factorial x^(n) = Gamma(x + n) / Gamma(x)
log_rising <- function(x, n) lgamma(x + n) - lgamma(x)

# P(a site is occupied by only the m specified nucleotides)
p_subset <- function(m, theta, n) {
    exp(log_rising(m * theta / 3, n) - log_rising(4 * theta / 3, n))
}

multi_frac_expected <- function(theta, n) {
    p1 <- p_subset(1, theta, n)
    p2 <- p_subset(2, theta, n)
    p_mono  <- 4 * p1
    p_bi    <- 6 * (p2 - 2 * p1)
    p_multi <- 1 + 8 * p1 - 6 * p2
    tibble(theta = theta, n = n,
           p_mono = p_mono, p_bi = p_bi, p_multi = p_multi,
           p_seg = 1 - p_mono,
           multi_frac = p_multi / (1 - p_mono))
}

# the three cases must partition the sample space, and each must be a probability
check <- multi_frac_expected(
    rep(c(0.001, 0.005, 0.015, 0.05, 0.1), each = 3),
    rep(c(16, 32, 64), times = 5)
)
stopifnot(
    all(abs(check$p_mono + check$p_bi + check$p_multi - 1) < 1e-9),
    all(check$p_bi > 0), all(check$p_multi > 0), all(check$p_multi < 1),
    all(check$multi_frac > 0), all(check$multi_frac < 1)
)
# and the figure 3 Watterson target must fall out of the same P_m
stopifnot(abs((1 - 4 * p_subset(1, 0.1, 20)) / sum(1 / seq_len(19)) - 0.0817) < 5e-4)
cat("expectation identities check out\n")

# ---------------------------------------------------------------- observed

read_wt <- function(arm, mode) {
    f <- file.path("..", "data", arm, "scales", "wgs", "w10000", mode,
                   "pixy_watterson_theta.txt")
    if (!file.exists(f)) {
        warning("missing ", f, call. = FALSE); return(tibble())
    }
    read_tsv(f, show_col_types = FALSE, progress = FALSE, na = c("", "NA")) |>
        transmute(arm = arm, mode = mode, population = pop,
                  no_sites, no_var_sites, weighted_no_sites,
                  raw_watterson_theta)
}

wt <- expand_grid(arm = ARMS, mode = c("biallelic", "multi")) |>
    pmap(read_wt) |>
    list_rbind()

if (nrow(wt) == 0) {
    cat("No WGS watterson_theta output found. Run 05_rad_scales.sbatch first.\n")
    quit(status = 0)
}

# pooled theta_W = sum(raw) / sum(weighted sites), as pixy aggregates windows
pooled <- wt |>
    group_by(arm, mode, population) |>
    summarise(sites        = sum(no_sites, na.rm = TRUE),
              var_sites    = sum(no_var_sites, na.rm = TRUE),
              weighted     = sum(weighted_no_sites, na.rm = TRUE),
              raw_total    = sum(raw_watterson_theta, na.rm = TRUE),
              thetaW       = raw_total / weighted,
              n_windows    = n(),
              .groups      = "drop")

observed <- pooled |>
    select(arm, population, mode, sites, var_sites, thetaW) |>
    pivot_wider(names_from = mode, values_from = c(sites, var_sites, thetaW)) |>
    left_join(arms_cfg, by = "arm") |>
    mutate(
        species    = species_lab[arm],
        n_chrom    = n_per_pop * ploidy,
        n_multi    = var_sites_multi - var_sites_biallelic,
        multi_frac_obs = n_multi / var_sites_multi
    )

expected <- observed |>
    select(arm, population, theta = thetaW_multi, n = n_chrom) |>
    pmap(\(arm, population, theta, n)
         multi_frac_expected(theta, n) |> mutate(arm = arm, population = population)) |>
    list_rbind() |>
    select(arm, population, multi_frac_exp = multi_frac,
           p_seg_exp = p_seg, p_multi_exp = p_multi)

# constant-rate theta reproducing the observed share at this n (descriptive, not an estimate)
theta_for_frac <- function(target_frac, n) {
    f <- function(th) multi_frac_expected(th, n)$multi_frac - target_frac
    if (f(1e-5) > 0 || f(2) < 0) return(NA_real_)
    uniroot(f, lower = 1e-5, upper = 2, tol = 1e-10)$root
}

frac_tbl <- observed |>
    left_join(expected, by = c("arm", "population")) |>
    rowwise() |>
    mutate(theta_implied = theta_for_frac(multi_frac_obs, n_chrom)) |>
    ungroup() |>
    mutate(
        obs_over_exp = multi_frac_obs / multi_frac_exp,
        excess_pct   = 100 * (obs_over_exp - 1),
        theta_inflation = theta_implied / thetaW_multi
    ) |>
    select(arm, species, population, ploidy, n_per_pop, n_chrom,
           thetaW = thetaW_multi, thetaW_biallelic = thetaW_biallelic,
           sites = sites_multi,
           var_sites_multi_run = var_sites_multi,
           var_sites_biallelic_run = var_sites_biallelic,
           n_multiallelic = n_multi,
           multi_frac_obs, multi_frac_exp, obs_over_exp, excess_pct,
           theta_implied, theta_inflation) |>
    arrange(arm, population)

write_tsv(frac_tbl, "multiallelic_frac_observed.tsv")

# cross-check the site-count route against the independent bcftools count
bcftools_counts <- ARMS |>
    map(\(a) {
        f <- file.path("..", "data", a, "support", paste0(a, ".extra_alleles.tsv.gz"))
        if (!file.exists(f)) return(tibble())
        read_tsv(f, show_col_types = FALSE, progress = FALSE,
                 col_types = cols(.default = col_character())) |>
            summarise(arm = a, bcftools_multi_sites = n_distinct(pos))
    }) |>
    list_rbind()

if (nrow(bcftools_counts) > 0) {
    cross <- frac_tbl |>
        group_by(arm, species) |>
        summarise(pixy_multi_sites = max(n_multiallelic), .groups = "drop") |>
        left_join(bcftools_counts, by = "arm") |>
        mutate(ratio = pixy_multi_sites / bcftools_multi_sites)
    cat("\ncross-check, pixy site-count difference vs bcftools -m3:\n")
    print(as.data.frame(cross), row.names = FALSE)
    # bcftools counts >= 3 alleles across all samples, pixy per population, so ratio < 1 is expected
    if (any(cross$ratio > 1.02, na.rm = TRUE)) {
        warning("pixy multiallelic count exceeds the bcftools count -- ",
                "the site-count route may not mean what this script assumes",
                call. = FALSE)
    }
}

# ---------------------------------------------------------------- curve

curve <- expand_grid(
    theta = 10^seq(log10(5e-4), log10(0.12), length.out = 160),
    n = sort(unique(observed$n_chrom))
) |>
    pmap(\(theta, n) multi_frac_expected(theta, n)) |>
    list_rbind()

write_tsv(curve, "multiallelic_frac_curve.tsv")

p <- ggplot(curve, aes(theta, multi_frac, colour = factor(n))) +
    geom_line(linewidth = 0.6) +
    geom_vline(xintercept = HUMAN_THETA, linetype = "dotted", linewidth = 0.4) +
    annotate("text", x = HUMAN_THETA, y = Inf, label = "human theta ~ 0.001",
             hjust = -0.05, vjust = 1.6, size = 2.7) +
    geom_point(data = frac_tbl,
               aes(thetaW, multi_frac_obs, shape = species),
               colour = "black", size = 2.4, inherit.aes = FALSE) +
    scale_x_log10(labels = scales::label_number(accuracy = 0.001)) +
    scale_y_continuous(labels = scales::percent) +
    scale_colour_viridis_d(end = 0.85) +
    labs(x = expression(theta), y = "multiallelic share of segregating sites",
         colour = "sampled gene copies", shape = NULL,
         title = "Multiallelic sites scale steeply with theta",
         subtitle = paste("Lines: constant-rate JC69 expectation (Tajima 1996), a",
                          "LOWER bound -- rate heterogeneity and\ntransition bias",
                          "both raise the share. Points: the two empirical",
                          "populations at their\nown observed theta_W, which sit",
                          "above it. The order-of-magnitude gap from human theta",
                          "\nis why 16 individuals suffice here and not in humans.")) +
    theme_bw(base_size = 10) +
    theme(legend.position = "top", legend.box = "vertical",
          panel.grid.minor = element_blank())

ggsave(file.path(fig_dir, "multiallelic_frac.pdf"), p, width = 7, height = 5.5)

# ---------------------------------------------------------------- console report

cat("\nWrote multiallelic_frac_observed.tsv, multiallelic_frac_curve.tsv,\n",
    "      figs/multiallelic_frac.pdf\n\n", sep = "")

frac_tbl |>
    transmute(species, population, n_chrom,
              thetaW = signif(thetaW, 4),
              segregating = var_sites_multi_run,
              multiallelic = n_multiallelic,
              `observed %` = round(100 * multi_frac_obs, 3),
              `expected %` = round(100 * multi_frac_exp, 3),
              `obs/exp` = round(obs_over_exp, 2),
              `theta implied` = signif(theta_implied, 4),
              `x theta_W` = round(theta_inflation, 2)) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\nREAD THIS BEFORE QUOTING THE TABLE.\n",
    "The observed multiallelic share sits ", sprintf("%.1f", min(frac_tbl$obs_over_exp)),
    "-", sprintf("%.1f", max(frac_tbl$obs_over_exp)), "x above the constant-rate\n",
    "JC69 expectation, so this comparison cannot exclude genotyping error.\n",
    "A constant mutation rate at every site\n",
    "is a lower bound on the neutral multiallelic share -- rate heterogeneity and\n",
    "transition bias both raise it -- so the excess is expected, but it is not an\n",
    "upper bound on error. Read support is examined in 03_uplift_ladder.R.\n",
    sep = "")

cat("\nexpected multiallelic share at the two thetas that matter:\n")
bind_rows(
    multi_frac_expected(HUMAN_THETA, 32) |> mutate(case = "human theta, n = 32"),
    multi_frac_expected(0.015, 32) |> mutate(case = "theta = 0.015, n = 32"),
    multi_frac_expected(0.015, 64) |> mutate(case = "theta = 0.015, n = 64")
) |>
    transmute(case, theta, n,
              `segregating %` = round(100 * p_seg, 3),
              `multiallelic share %` = round(100 * multi_frac, 3)) |>
    as.data.frame() |>
    print(row.names = FALSE)
