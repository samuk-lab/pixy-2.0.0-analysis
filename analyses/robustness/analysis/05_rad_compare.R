#!/usr/bin/env Rscript
# in-silico ddRAD: analysis scale and data sufficiency (Supplementary Notes 3 and 4)
#   -> rad_digest_table.tsv, rad_footprint.tsv, rad_window_error.tsv, rad_recommendations.tsv,
#      rad_degrade_error.tsv, figs/rad_scales.pdf, figs/rad_degrade.pdf

suppressPackageStartupMessages({
    library(tidyverse)
})

fig_dir <- "figs"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

AGG     <- "../data/aggregated"
ARMS    <- c("anopheles", "arenosa")
MODES   <- c("biallelic", "multi")
WINDOWS <- c("w10000", "w100000", "w1000000")
RATIO_STATS <- c("pi", "dxy")         # have count_diffs / count_comparisons
ALL_STATS   <- c("pi", "dxy", "fst")
# relative-error targets the recommendations table reports
TARGETS <- c(0.05, 0.10, 0.20)

species_lab <- c(anopheles = "Anopheles gambiae", arenosa = "Arabidopsis arenosa")
scale_lab   <- c(locus = "per RAD locus", w10000 = "10 kb",
                 w100000 = "100 kb", w1000000 = "1 Mb")

pairs <- read_tsv("../config/enzymes.tsv", show_col_types = FALSE)$pair_id

# ---------------------------------------------------------------- helpers

# one pixy output file -> tidy rows with a single `value` and a single `comparison`
read_pixy <- function(path, stat) {
    if (!file.exists(path)) return(tibble())
    df <- read_tsv(path, show_col_types = FALSE, progress = FALSE, na = c("", "NA"))
    if (nrow(df) == 0) return(tibble())
    cmp <- if ("pop2" %in% names(df)) paste(df$pop1, df$pop2, sep = "-") else df$pop
    val <- switch(stat,
        pi    = df$avg_pi,
        dxy   = df$avg_dxy,
        fst   = df$avg_hudson_fst,
        watterson_theta = df$avg_watterson_theta,
        tajima_d        = df$tajima_d
    )
    n_sites <- if (stat == "fst") df$no_snps else df$no_sites
    tibble(
        comparison = cmp,
        chromosome = df$chromosome,
        window_pos_1 = df$window_pos_1,
        window_pos_2 = df$window_pos_2,
        value   = val,
        n_sites = n_sites,
        diffs       = if ("count_diffs" %in% names(df)) df$count_diffs else NA_real_,
        comparisons = if ("count_comparisons" %in% names(df)) df$count_comparisons else NA_real_
    )
}

# ---------------------------------------------------------------- digest table

digest <- ARMS |>
    map(\(a) {
        f <- file.path(AGG, paste0(a, ".rad_digest_summary.tsv"))
        if (!file.exists(f)) return(tibble())
        read_tsv(f, show_col_types = FALSE)
    }) |>
    list_rbind()

loci <- expand_grid(arm = ARMS, pair = pairs) |>
    pmap(\(arm, pair) {
        f <- file.path(AGG, paste0(arm, ".", pair, ".loci.tsv"))
        if (!file.exists(f)) return(tibble())
        read_tsv(f, show_col_types = FALSE) |> mutate(arm = arm, pair = pair)
    }) |>
    list_rbind()

if (nrow(digest) == 0 || nrow(loci) == 0) {
    cat("No RAD build output found. Run 04_rad_build.sbatch first.\n")
    quit(status = 0)
}

digest_table <- digest |>
    left_join(
        loci |>
            group_by(arm, pair_id = pair) |>
            summarise(callable_sites   = sum(n_callable),
                      zero_callable    = sum(n_callable == 0),
                      median_callable  = median(n_callable),
                      q25_callable     = quantile(n_callable, 0.25),
                      q75_callable     = quantile(n_callable, 0.75),
                      .groups = "drop"),
        by = c("arm", "pair_id")
    ) |>
    mutate(species = species_lab[arm],
           callable_frac_chrom = callable_sites / chrom_len,
           callable_per_locus  = callable_sites / n_loci) |>
    relocate(species, .after = arm)

write_tsv(digest_table, "rad_digest_table.tsv")

# ---------------------------------------------------------------- load scales

scales_grid <- expand_grid(
    arm = ARMS,
    dataset = c("wgs", pairs),
    scale = c("locus", WINDOWS),
    mode = MODES,
    stat = ALL_STATS
) |>
    # wgs was not run per locus (there is no BED for it)
    filter(!(dataset == "wgs" & scale == "locus"))

scale_runs <- scales_grid |>
    pmap(\(arm, dataset, scale, mode, stat) {
        p <- file.path("..", "data", arm, "scales", dataset, scale, mode,
                       paste0("pixy_", stat, ".txt"))
        r <- read_pixy(p, stat)
        if (nrow(r) == 0) return(tibble())
        r |> mutate(arm = arm, dataset = dataset, scale = scale,
                    mode = mode, stat = stat)
    }) |>
    list_rbind()

if (nrow(scale_runs) == 0) {
    cat("No scales output found. Run 05_rad_scales.sbatch first.\n")
    quit(status = 0)
}

cat("scales rows:", nrow(scale_runs), "\n")

# ---------------------------------------------------------------- footprint effect

# exact pooled estimate over everything the dataset covers, for the ratio stats
pooled <- scale_runs |>
    filter(stat %in% RATIO_STATS, !is.na(diffs), !is.na(comparisons)) |>
    # any one scale covers the same sites; w10000 tiles the chromosome, so use it
    filter(scale == "w10000") |>
    group_by(arm, dataset, mode, stat, comparison) |>
    summarise(sites = sum(n_sites, na.rm = TRUE),
              pooled_value = sum(diffs) / sum(comparisons),
              n_windows = n(), .groups = "drop")

footprint <- pooled |>
    filter(dataset != "wgs") |>
    left_join(pooled |> filter(dataset == "wgs") |>
                  select(arm, mode, stat, comparison,
                         wgs_value = pooled_value, wgs_sites = sites),
              by = c("arm", "mode", "stat", "comparison")) |>
    mutate(species = species_lab[arm],
           footprint_diff_pct = 100 * (pooled_value / wgs_value - 1),
           site_frac = sites / wgs_sites) |>
    select(arm, species, dataset, mode, stat, comparison,
           rad_pooled = pooled_value, wgs_chromosome = wgs_value,
           footprint_diff_pct, rad_sites = sites, wgs_sites, site_frac) |>
    arrange(arm, stat, dataset, mode, comparison)

write_tsv(footprint, "rad_footprint.tsv")

# ---------------------------------------------------------------- precision effect

# window-matched: the same physical window, RAD against WGS
wgs_windows <- scale_runs |>
    filter(dataset == "wgs") |>
    select(arm, scale, mode, stat, comparison, chromosome,
           window_pos_1, window_pos_2,
           wgs_value = value, wgs_sites = n_sites)

matched <- scale_runs |>
    filter(dataset != "wgs", scale %in% WINDOWS) |>
    inner_join(wgs_windows,
               by = c("arm", "scale", "mode", "stat", "comparison",
                      "chromosome", "window_pos_1", "window_pos_2")) |>
    filter(!is.na(value), !is.na(wgs_value), wgs_value != 0, n_sites > 0) |>
    mutate(
        rel_err = (value - wgs_value) / wgs_value,
        abs_rel_err = abs(rel_err)
    )

cat("window-matched rows:", nrow(matched), "\n")

# bins of callable sites per window, log-spaced
site_bins <- c(0, 10, 30, 100, 300, 1000, 3000, 10000, Inf)
bin_labels <- c("1-10", "11-30", "31-100", "101-300", "301-1000",
                "1001-3000", "3001-10000", ">10000")

window_error <- matched |>
    mutate(site_bin = cut(n_sites, breaks = site_bins, labels = bin_labels)) |>
    group_by(arm, dataset, scale, mode, stat, site_bin) |>
    summarise(
        n_windows        = n(),
        median_sites     = median(n_sites),
        median_abs_err   = median(abs_rel_err),
        p95_abs_err      = quantile(abs_rel_err, 0.95),
        mean_signed_err  = mean(rel_err),
        sd_err           = sd(rel_err),
        .groups          = "drop"
    ) |>
    mutate(species = species_lab[arm], .after = arm) |>
    filter(n_windows >= 5)

write_tsv(window_error, "rad_window_error.tsv")

# the same error over ALL windows of a scale, not binned: the numbers the text quotes
window_error_overall <- matched |>
    group_by(arm, dataset, scale, mode, stat) |>
    summarise(
        n_windows      = n(),
        median_sites   = median(n_sites),
        median_abs_err = median(abs_rel_err),
        q25_abs_err    = quantile(abs_rel_err, 0.25),
        q75_abs_err    = quantile(abs_rel_err, 0.75),
        p95_abs_err    = quantile(abs_rel_err, 0.95),
        .groups        = "drop"
    ) |>
    mutate(species = species_lab[arm], .after = arm)

write_tsv(window_error_overall, "rad_window_error_overall.tsv")

# ---------------------------------------------------------------- recommendations

# error is cumulative over windows at or above each threshold (per-bin error is not monotone)
# windows whose WGS value is in the bottom 1% are dropped first: relative error divides by it
err_floor <- matched |>
    group_by(arm, scale, mode, stat) |>
    summarise(wgs_floor = quantile(abs(wgs_value), 0.01), .groups = "drop")

matched_trim <- matched |>
    left_join(err_floor, by = c("arm", "scale", "mode", "stat")) |>
    filter(abs(wgs_value) > wgs_floor)

rec_input <- matched_trim |>
    group_by(arm, scale, mode, stat) |>
    group_modify(\(d, key) {
        # 20 candidate thresholds spread over the observed site counts
        cand <- unique(quantile(d$n_sites, probs = seq(0, 0.95, 0.05), type = 1))
        map(cand, \(t) {
            keep <- d$n_sites >= t
            tibble(threshold_sites = t,
                   n_windows      = sum(keep),
                   median_sites   = median(d$n_sites[keep]),
                   p95_abs_err    = quantile(d$abs_rel_err[keep], 0.95),
                   median_abs_err = median(d$abs_rel_err[keep]))
        }) |> list_rbind()
    }) |>
    ungroup() |>
    filter(n_windows >= 20)

recommendations <- TARGETS |>
    map(\(tgt) {
        # the LOWEST threshold whose retained windows meet the target
        hit <- rec_input |>
            filter(p95_abs_err <= tgt) |>
            group_by(arm, scale, mode, stat) |>
            slice_min(threshold_sites, n = 1, with_ties = FALSE) |>
            ungroup() |>
            transmute(arm, scale, mode, stat,
                      min_callable_sites = threshold_sites,
                      median_callable_sites = median_sites,
                      achieved_p95 = p95_abs_err,
                      achieved_median = median_abs_err,
                      n_windows_retained = n_windows)

        # unrescued scales stay as "not achievable"; `best_p95` is the error at the strictest threshold
        rec_input |>
            group_by(arm, scale, mode, stat) |>
            summarise(best_p95 = min(p95_abs_err),
                      best_threshold = threshold_sites[which.min(p95_abs_err)],
                      .groups = "drop") |>
            left_join(hit, by = c("arm", "scale", "mode", "stat")) |>
            mutate(target_p95_rel_err = tgt,
                   feasible = !is.na(min_callable_sites))
    }) |>
    list_rbind() |>
    relocate(target_p95_rel_err, .after = stat) |>
    mutate(species = species_lab[arm], .after = arm) |>
    arrange(stat, scale, arm, mode, target_p95_rel_err)

write_tsv(recommendations, "rad_recommendations.tsv")

# ---------------------------------------------------------------- degradation

deg_files <- ARMS |>
    map(\(a) tibble(arm = a,
                    path = list.files(file.path("..", "data", a, "degrade"),
                                      pattern = "\\.(pi|dxy|fst)\\.tsv$",
                                      full.names = TRUE))) |>
    list_rbind()

# read each task file, summarise immediately, discard: the full set is >2 GB
summarise_deg <- function(path) {
    stat <- str_match(basename(path), "\\.(pi|dxy|fst)\\.tsv$")[, 2]
    df <- read_tsv(path, show_col_types = FALSE, progress = FALSE, na = c("", "NA"))
    if (nrow(df) == 0) return(tibble())
    cmp <- if ("pop2" %in% names(df)) paste(df$pop1, df$pop2, sep = "-") else df$pop
    val <- switch(stat, pi = df$avg_pi, dxy = df$avg_dxy, fst = df$avg_hudson_fst)
    n_sites <- if (stat == "fst") df$no_snps else df$no_sites
    tibble(arm = df$arm, dataset = df$dataset, ladder = df$ladder,
           # read as character: the ladders mix fractions and N50s in bp
           level = as.character(df$level), rep = df$rep,
           scale = df$scale, mode = df$mode,
           comparison = cmp, stat = stat,
           window_pos_1 = df$window_pos_1, window_pos_2 = df$window_pos_2,
           value = val, n_sites = n_sites,
           diffs = if ("count_diffs" %in% names(df)) df$count_diffs else NA_real_,
           comparisons = if ("count_comparisons" %in% names(df)) df$count_comparisons else NA_real_) |>
        filter(!is.na(value)) |>
        group_by(arm, dataset, ladder, level, rep, scale, mode, comparison, stat) |>
        summarise(
            n_windows       = n(),
            median_sites    = median(n_sites, na.rm = TRUE),
            mean_window_val = mean(value, na.rm = TRUE),
            sd_window_val   = sd(value, na.rm = TRUE),
            pooled_val      = if (all(is.na(diffs))) NA_real_
                              else sum(diffs, na.rm = TRUE) / sum(comparisons, na.rm = TRUE),
            frac_windows_lt30 = mean(n_sites < 30, na.rm = TRUE),
            .groups = "drop"
        )
}

deg <- deg_files$path |> map(summarise_deg) |> list_rbind()

if (nrow(deg) > 0) {
    # reference: the undegraded run at the same arm/dataset/scale/mode, from scales/
    # wgs is kept here: the fragmentation ladder is referenced against it
    ref_pooled <- scale_runs |>
        filter(stat %in% RATIO_STATS) |>
        group_by(arm, dataset, scale, mode, stat, comparison) |>
        summarise(ref_pooled = sum(diffs, na.rm = TRUE) / sum(comparisons, na.rm = TRUE),
                  .groups = "drop")
    ref_window <- scale_runs |>
        group_by(arm, dataset, scale, mode, stat, comparison) |>
        summarise(ref_mean_window = mean(value, na.rm = TRUE), .groups = "drop")

    degrade_error <- deg |>
        # frag ladder reference: intact WGS at the same 10 kb window size
        mutate(ref_dataset = if_else(ladder == "frag", "wgs", dataset),
               ref_scale   = if_else(ladder == "frag", "w10000", scale)) |>
        left_join(ref_pooled,
                  by = c("arm", "ref_dataset" = "dataset", "ref_scale" = "scale",
                         "mode", "stat", "comparison")) |>
        left_join(ref_window,
                  by = c("arm", "ref_dataset" = "dataset", "ref_scale" = "scale",
                         "mode", "stat", "comparison")) |>
        mutate(
            species = species_lab[arm],
            pooled_rel_err = if_else(!is.na(ref_pooled) & ref_pooled != 0,
                                     (pooled_val - ref_pooled) / ref_pooled, NA_real_),
            window_rel_err = if_else(!is.na(ref_mean_window) & ref_mean_window != 0,
                                     (mean_window_val - ref_mean_window) / ref_mean_window,
                                     NA_real_)
        )

    degrade_summary <- degrade_error |>
        group_by(species, arm, dataset, ladder, level, scale, mode, stat, comparison) |>
        summarise(
            n_reps            = n(),
            median_sites      = median(median_sites, na.rm = TRUE),
            mean_pooled_bias  = mean(pooled_rel_err, na.rm = TRUE),
            sd_pooled         = sd(pooled_rel_err, na.rm = TRUE),
            mean_window_bias  = mean(window_rel_err, na.rm = TRUE),
            sd_window_spread  = mean(sd_window_val, na.rm = TRUE),
            frac_windows_lt30 = mean(frac_windows_lt30, na.rm = TRUE),
            .groups = "drop"
        )

    write_tsv(degrade_summary, "rad_degrade_error.tsv")
} else {
    degrade_summary <- tibble()
    warning("no degrade output found", call. = FALSE)
}

# ---------------------------------------------------------------- figures

stat_labeller <- c(pi = "pi", dxy = "d[XY]", fst = "F[ST]")

p_err <- window_error |>
    filter(mode == "multi") |>
    mutate(stat_lab = factor(stat_labeller[stat], levels = stat_labeller),
           scale_lab = factor(scale_lab[scale], levels = scale_lab[WINDOWS])) |>
    ggplot(aes(median_sites, p95_abs_err, colour = dataset, shape = species)) +
    geom_hline(yintercept = TARGETS, linetype = "dotted", linewidth = 0.3,
               colour = "grey40") +
    geom_line(aes(group = interaction(dataset, species)), linewidth = 0.5) +
    geom_point(size = 1.6) +
    facet_grid(stat_lab ~ scale_lab,
               labeller = labeller(stat_lab = label_parsed)) +
    scale_x_log10(labels = scales::label_number(big.mark = ",")) +
    scale_y_log10(labels = scales::percent) +
    scale_colour_brewer(palette = "Set2") +
    labs(x = "callable sites in the window (median of bin)",
         y = "95th-percentile relative error vs the WGS window",
         colour = "enzyme pair", shape = NULL,
         title = "What a window estimate costs when callable sites are scarce",
         subtitle = paste("Window-matched: each RAD window against the WGS run at the",
                          "same coordinates, so the\ncomparison isolates missing sites",
                          "from real variation between windows.",
                          "Dotted: 5/10/20%.")) +
    theme_bw(base_size = 9) +
    theme(legend.position = "top", legend.box = "vertical",
          panel.grid.minor = element_blank())

ggsave(file.path(fig_dir, "rad_scales.pdf"), p_err, width = 8, height = 6.5)

if (nrow(degrade_summary) > 0) {
    p_deg <- degrade_summary |>
        filter(mode == "multi", ladder %in% c("sites", "loci"), stat != "fst") |>
        mutate(stat_lab = factor(stat_labeller[stat], levels = stat_labeller[c("pi", "dxy")]),
               level = as.numeric(level),
               ladder_lab = recode(ladder, sites = "site thinning",
                                   loci = "locus dropout"),
               scale_lab = factor(scale_lab[scale],
                                  levels = scale_lab[c("locus", "w100000", "w1000000")])) |>
        ggplot(aes(level, mean_pooled_bias, colour = scale_lab,
                   linetype = dataset)) +
        geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey30") +
        geom_line(linewidth = 0.5) +
        geom_point(size = 1.4) +
        geom_errorbar(aes(ymin = mean_pooled_bias - sd_pooled,
                          ymax = mean_pooled_bias + sd_pooled),
                      width = 0.02, linewidth = 0.3) +
        facet_grid(stat_lab ~ ladder_lab + species,
                   labeller = labeller(stat_lab = label_parsed)) +
        scale_x_continuous(labels = scales::percent) +
        scale_y_continuous(labels = scales::percent) +
        scale_colour_viridis_d(end = 0.85) +
        labs(x = "fraction retained", y = "bias of the pooled estimate",
             colour = "analysis scale", linetype = "enzyme pair",
             title = "Degradation ladders on the RAD dataset",
             subtitle = paste("Pooled estimate (ratio of sums) against the undegraded",
                              "RAD dataset; bars are +/-1 SD over 20 replicates.")) +
        theme_bw(base_size = 9) +
        theme(legend.position = "top", legend.box = "vertical",
              panel.grid.minor = element_blank())

    ggsave(file.path(fig_dir, "rad_degrade.pdf"), p_deg, width = 9, height = 6)
}

# ---------------------------------------------------------------- console report

cat("\nWrote rad_digest_table.tsv, rad_footprint.tsv, rad_window_error.tsv,\n",
    "      rad_recommendations.tsv, rad_degrade_error.tsv,\n",
    "      figs/rad_scales.pdf, figs/rad_degrade.pdf\n\n", sep = "")

cat("RAD digest:\n")
digest_table |>
    transmute(species, pair_id, n_loci, mean_locus_len = round(mean_locus_len, 1),
              callable_sites, zero_callable,
              median_callable, `% of chromosome` = round(100 * frac_chrom, 3)) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\nfootprint effect -- RAD pooled over all loci vs WGS over the chromosome:\n")
footprint |>
    filter(mode == "multi") |>
    transmute(species, dataset, stat, comparison,
              rad = signif(rad_pooled, 5), wgs = signif(wgs_chromosome, 5),
              `diff %` = round(footprint_diff_pct, 2),
              `site %` = round(100 * site_frac, 2)) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\nwindow-matched error by scale (multiallelic, richest site bin of each scale):\n")
window_error |>
    filter(mode == "multi") |>
    group_by(species, stat, scale) |>
    slice_max(median_sites, n = 1) |>
    ungroup() |>
    transmute(species, stat, scale = scale_lab[scale],
              richest_bin_sites = median_sites,
              median_err = scales::percent(median_abs_err, accuracy = 0.1),
              p95_err = scales::percent(p95_abs_err, accuracy = 0.1)) |>
    arrange(stat, species, scale) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\nrecommendations -- callable sites per window for a 95th-percentile",
    "relative error target\n(multiallelic mode; 'not achievable' means no site",
    "count at that scale reaches it):\n")
recommendations |>
    filter(mode == "multi") |>
    transmute(species, stat, scale = scale_lab[scale],
              target = scales::percent(target_p95_rel_err, accuracy = 1),
              min_sites = if_else(feasible, as.character(min_callable_sites),
                                  "not achievable"),
              achieved_p95 = if_else(feasible,
                                     scales::percent(achieved_p95, accuracy = 0.1),
                                     paste0("best ",
                                            scales::percent(best_p95, accuracy = 0.1)))) |>
    arrange(stat, scale, species, target) |>
    as.data.frame() |>
    print(row.names = FALSE)

if (nrow(degrade_summary) > 0) {
    # F_ST has no count columns (no --fst_components), so no pooled value
    cat("\ndegradation ladders, pooled bias at the harshest level (5% retained):\n")
    degrade_summary |>
        filter(mode == "multi", ladder %in% c("sites", "loci"),
               stat %in% RATIO_STATS, level == "0.05", scale == "locus") |>
        transmute(species, dataset, ladder, stat, comparison,
                  `pooled bias %` = round(100 * mean_pooled_bias, 2),
                  `SD %` = round(100 * sd_pooled, 2),
                  `% windows <30 sites` = round(100 * frac_windows_lt30, 1)) |>
        as.data.frame() |>
        print(row.names = FALSE)

    cat("\nassembly fragmentation (WGS, 10 kb windows truncated at scaffold ends):\n")
    degrade_summary |>
        filter(mode == "multi", ladder == "frag", stat == "pi") |>
        transmute(species, N50 = level, comparison,
                  median_sites,
                  `mean window value bias %` = round(100 * mean_window_bias, 2),
                  `% windows <30 sites` = round(100 * frac_windows_lt30, 1)) |>
        as.data.frame() |>
        print(row.names = FALSE)
}
