#!/usr/bin/env Rscript
# sequencing depth and read support for multiallelic calls (Supplementary Note 2; Table S3, Figure S4)
#   -> depth_per_sample_table.tsv, depth_per_population.tsv, support_breakdown.tsv, support_by_copies.tsv,
#      figs/depth_support.pdf; inputs from 02_depth_support.sbatch

suppressPackageStartupMessages({
    library(tidyverse)
})

fig_dir <- "figs"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

AGG  <- "../data/aggregated"
ARMS <- c("anopheles", "arenosa")
MIN_DP <- 5        # the filter threshold stated in the Methods

species_lab <- c(anopheles = "Anopheles gambiae", arenosa = "Arabidopsis arenosa")

# ---------------------------------------------------------------- depth

depth <- ARMS |>
    map(\(a) {
        f <- file.path(AGG, paste0(a, ".depth_per_sample.tsv"))
        if (!file.exists(f)) {
            warning("missing ", f, call. = FALSE); return(tibble())
        }
        read_tsv(f, show_col_types = FALSE)
    }) |>
    list_rbind()

if (nrow(depth) == 0) {
    cat("No depth tables found. Run 02_depth_support.sbatch first.\n")
    quit(status = 0)
}

depth_tbl <- depth |>
    mutate(species = species_lab[arm],
           iqr_dp = q75_dp - q25_dp) |>
    select(arm, species, population, sample, n_sites, n_no_depth,
           mean_dp, median_dp, q25_dp, q75_dp, iqr_dp, frac_dp_ge5) |>
    arrange(arm, population, sample)

write_tsv(depth_tbl, "depth_per_sample_table.tsv")

depth_pop <- depth_tbl |>
    group_by(arm, species, population) |>
    summarise(
        n_samples    = n(),
        # min/max before mean: summarise() evaluates in order
        min_mean_dp  = min(mean_dp),
        max_mean_dp  = max(mean_dp),
        mean_dp      = mean(mean_dp),
        median_dp    = median(median_dp),
        min_frac_ge  = min(frac_dp_ge5),
        mean_frac_ge = mean(frac_dp_ge5),
        mean_n_sites = mean(n_sites),
        .groups      = "drop"
    ) |>
    relocate(mean_dp, .before = min_mean_dp)

write_tsv(depth_pop, "depth_per_population.tsv")

# ---------------------------------------------------------------- support

support <- ARMS |>
    map(\(a) {
        f <- file.path("..", "data", a, "support", paste0(a, ".extra_alleles.tsv.gz"))
        if (!file.exists(f)) {
            warning("missing ", f, call. = FALSE); return(tibble())
        }
        read_tsv(f, show_col_types = FALSE, progress = FALSE,
                 col_types = cols(chrom = col_character(), pos = col_double(),
                                  allele = col_character(),
                                  carrier_reads = col_character(),
                                  reads_total = col_double(),
                                  reads_min_carrier = col_double(),
                                  .default = col_double())) |>
            mutate(arm = a)
    }) |>
    list_rbind()

if (nrow(support) == 0) {
    cat("No extra-allele tables found. Run 02_depth_support.sbatch first.\n")
    quit(status = 0)
}

support_breakdown <- support |>
    group_by(arm) |>
    summarise(
        species            = first(species_lab[arm]),
        n_multi_sites      = n_distinct(pos),
        n_extra_alleles    = n(),
        extra_per_site     = n() / n_distinct(pos),
        # copy number of the extra allele in the whole sample
        frac_singleton     = mean(copies == 1),
        frac_copies_ge2    = mean(copies >= 2),
        median_copies      = median(copies),
        # how many individuals carry it
        frac_one_carrier   = mean(carriers == 1),
        median_carriers    = median(carriers),
        # read support, from the raw VCF
        n_reads_known      = sum(!is.na(reads_min_carrier)),
        frac_reads_unknown = mean(is.na(reads_min_carrier)),
        median_reads_total = median(reads_total, na.rm = TRUE),
        median_min_reads   = median(reads_min_carrier, na.rm = TRUE),
        frac_weak_carrier  = mean(reads_min_carrier < 2, na.rm = TRUE),
        frac_min_reads_ge5 = mean(reads_min_carrier >= MIN_DP, na.rm = TRUE),
        # the two conditions the ladder tightens, jointly
        frac_singleton_or_weak = mean(copies == 1 | reads_min_carrier < 2, na.rm = TRUE),
        .groups            = "drop"
    ) |>
    relocate(species, .after = arm)

write_tsv(support_breakdown, "support_breakdown.tsv")

support_by_copies <- support |>
    mutate(copies_bin = if_else(copies >= 6, "6+", as.character(copies))) |>
    count(arm, copies_bin, name = "n_alleles") |>
    group_by(arm) |>
    mutate(frac = n_alleles / sum(n_alleles)) |>
    ungroup() |>
    arrange(arm, suppressWarnings(as.numeric(copies_bin)))

write_tsv(support_by_copies, "support_by_copies.tsv")

# ---------------------------------------------------------------- figure

p_depth <- depth_tbl |>
    mutate(sample = fct_reorder(sample, mean_dp)) |>
    ggplot(aes(mean_dp, sample, colour = population)) +
    geom_segment(aes(x = q25_dp, xend = q75_dp, yend = sample),
                 linewidth = 0.6, alpha = 0.7) +
    geom_point(size = 1.4) +
    geom_vline(xintercept = MIN_DP, linetype = "41", linewidth = 0.4) +
    facet_wrap(~ species, scales = "free", ncol = 2) +
    scale_colour_brewer(palette = "Dark2") +
    labs(x = "depth (mean, with interquartile range)", y = NULL,
         colour = NULL,
         subtitle = paste0("Per-sample depth over retained sites. ",
                           "Dashed: the DP >= ", MIN_DP, " filter threshold.")) +
    theme_bw(base_size = 9) +
    theme(legend.position = "top", panel.grid.minor = element_blank())

p_copies <- support_by_copies |>
    mutate(species = species_lab[arm],
           copies_bin = fct_inorder(copies_bin)) |>
    ggplot(aes(copies_bin, frac)) +
    geom_col(fill = "grey60") +
    facet_wrap(~ species, ncol = 2) +
    scale_y_continuous(labels = scales::percent) +
    labs(x = "copies of the extra allele in the sample", y = "of extra alleles",
         subtitle = paste("Copy number of the third-or-lower allele at",
                          "multiallelic SNPs.")) +
    theme_bw(base_size = 9) +
    theme(panel.grid.minor = element_blank())

p_reads <- support |>
    filter(!is.na(reads_min_carrier)) |>
    mutate(species = species_lab[arm],
           reads_bin = cut(reads_min_carrier,
                           breaks = c(-Inf, 1, 2, 3, 5, 10, Inf),
                           labels = c("1", "2", "3", "4-5", "6-10", "11+"))) |>
    count(species, reads_bin) |>
    group_by(species) |>
    mutate(frac = n / sum(n)) |>
    ungroup() |>
    ggplot(aes(reads_bin, frac)) +
    geom_col(fill = "grey60") +
    facet_wrap(~ species, ncol = 2) +
    scale_y_continuous(labels = scales::percent) +
    labs(x = "reads supporting the extra allele in its worst-supported carrier",
         y = "of extra alleles",
         subtitle = "Allelic depth from the raw GATK VCF.") +
    theme_bw(base_size = 9) +
    theme(panel.grid.minor = element_blank())

pdf(file.path(fig_dir, "depth_support.pdf"), width = 7.5, height = 9)
print(p_depth); print(p_copies); print(p_reads)
invisible(dev.off())

# ---------------------------------------------------------------- console report

cat("\nWrote depth_per_sample_table.tsv, depth_per_population.tsv,\n",
    "      support_breakdown.tsv, support_by_copies.tsv, figs/depth_support.pdf\n\n",
    sep = "")

cat("depth by population:\n")
depth_pop |>
    transmute(species, population, n_samples,
              mean_dp = round(mean_dp, 1),
              range_of_sample_means = paste0(round(min_mean_dp, 1), "-",
                                             round(max_mean_dp, 1)),
              `frac DP>=5` = round(mean_frac_ge, 4)) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\nextra-allele support:\n")
support_breakdown |>
    transmute(species, n_multi_sites, n_extra_alleles,
              `% singleton` = round(100 * frac_singleton, 1),
              `% one carrier` = round(100 * frac_one_carrier, 1),
              `% a carrier <2 reads` = round(100 * frac_weak_carrier, 1),
              `% min reads >=5` = round(100 * frac_min_reads_ge5, 1),
              `% singleton or weak` = round(100 * frac_singleton_or_weak, 1)) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\ncopy-number distribution of extra alleles:\n")
support_by_copies |>
    transmute(arm, copies_bin, n_alleles, pct = round(100 * frac, 1)) |>
    pivot_wider(names_from = arm, values_from = c(n_alleles, pct)) |>
    as.data.frame() |>
    print(row.names = FALSE)
