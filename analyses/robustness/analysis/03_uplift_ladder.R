#!/usr/bin/env Rscript
# multiallelic uplift under stricter extra-allele support (Supplementary Note 2, Figure S4c)
#   -> uplift_ladder.tsv, uplift_ladder_summary.tsv, figs/uplift_ladder.pdf; levels from ../config/support_levels.tsv
# windows pooled as a ratio of sums over pixy's raw counts, not a mean of window values

suppressPackageStartupMessages({
    library(tidyverse)
})

fig_dir <- "figs"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

ARMS   <- c("anopheles", "arenosa")
WINDOW <- "w10000"
MODES  <- c("biallelic", "multi")

species_lab <- c(anopheles = "Anopheles gambiae", arenosa = "Arabidopsis arenosa")

levels_tbl <- read_tsv("../config/support_levels.tsv", show_col_types = FALSE)
LEVELS <- levels_tbl$level

# ---------------------------------------------------------------- load

read_pixy <- function(arm, level, mode, stat) {
    f <- file.path("..", "data", arm, "uplift", level, WINDOW, mode,
                   paste0("pixy_", stat, ".txt"))
    if (!file.exists(f)) {
        warning("missing ", f, call. = FALSE); return(tibble())
    }
    df <- read_tsv(f, show_col_types = FALSE, progress = FALSE,
                   na = c("", "NA"))
    # collapse pi `pop` and dxy `pop1`/`pop2` to one label while `stat` is still a scalar
    cmp <- if (stat == "dxy") paste(df$pop1, df$pop2, sep = "-") else df$pop
    df |>
        mutate(arm = arm, level = level, mode = mode, stat = stat,
               comparison = cmp) |>
        select(arm, level, mode, stat, comparison, chromosome,
               window_pos_1, window_pos_2, no_sites,
               count_diffs, count_comparisons)
}

grid <- expand_grid(arm = ARMS, level = LEVELS, mode = MODES,
                    stat = c("pi", "dxy"))

raw <- pmap(grid, read_pixy) |> list_rbind()

if (nrow(raw) == 0) {
    cat("No uplift output found. Run 03_uplift_ladder.sbatch first.\n")
    quit(status = 0)
}

# ---------------------------------------------------------------- pool

pooled <- raw |>
    group_by(arm, level, mode, stat, comparison) |>
    summarise(
        n_windows   = n(),
        sites       = sum(no_sites, na.rm = TRUE),
        diffs       = sum(count_diffs, na.rm = TRUE),
        comparisons = sum(count_comparisons, na.rm = TRUE),
        value       = diffs / comparisons,
        .groups     = "drop"
    ) |>
    mutate(species = species_lab[arm], .after = arm)

write_tsv(pooled, "uplift_ladder.tsv")

# ---------------------------------------------------------------- uplift

wide <- pooled |>
    select(arm, species, level, stat, comparison, mode, value, sites) |>
    pivot_wider(names_from = mode, values_from = c(value, sites))

uplift <- wide |>
    mutate(
        uplift_pct = 100 * (value_multi / value_biallelic - 1),
        extra_sites = sites_multi - sites_biallelic
    )

baseline <- uplift |>
    filter(level == "L0") |>
    select(arm, stat, comparison, uplift_L0 = uplift_pct)

summary_tbl <- uplift |>
    left_join(baseline, by = c("arm", "stat", "comparison")) |>
    left_join(levels_tbl, by = "level") |>
    mutate(
        # how much of the baseline uplift is still there once weak alleles go
        share_of_L0_pct = 100 * uplift_pct / uplift_L0
    ) |>
    select(arm, species, stat, comparison, level,
           min_copies, min_carriers, min_reads_per_carrier,
           biallelic = value_biallelic, multiallelic = value_multi,
           uplift_pct, uplift_L0, share_of_L0_pct,
           sites_biallelic, sites_multi, extra_sites, description) |>
    arrange(arm, stat, comparison, level)

write_tsv(summary_tbl, "uplift_ladder_summary.tsv")

# ---------------------------------------------------------------- figure

p <- summary_tbl |>
    mutate(stat_lab = factor(stat, levels = c("pi", "dxy"),
                             labels = c("pi", "d[XY]")),
           level = factor(level, levels = LEVELS)) |>
    ggplot(aes(level, uplift_pct, colour = comparison, group = comparison)) +
    geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey30") +
    geom_line(linewidth = 0.5) +
    geom_point(size = 1.8) +
    facet_grid(stat_lab ~ species, scales = "free_y",
               labeller = labeller(stat_lab = label_parsed)) +
    scale_colour_brewer(palette = "Dark2") +
    labs(x = "support required of the extra allele",
         y = "multiallelic uplift (%)", colour = NULL,
         title = "The multiallelic uplift under stricter read support",
         subtitle = paste("L0 baseline; L1 >=2 reads per carrier; L2 no singletons;",
                          "L3 >=2 carriers; L4 both.",
                          "\nEach level is a lower bound: the filters also remove",
                          "true rare alleles. 10 kb windows, pixy 2.2.3.")) +
    theme_bw(base_size = 10) +
    theme(legend.position = "top", panel.grid.minor = element_blank())

ggsave(file.path(fig_dir, "uplift_ladder.pdf"), p, width = 7.5, height = 6)

# ---------------------------------------------------------------- console report

cat("\nWrote uplift_ladder.tsv, uplift_ladder_summary.tsv,",
    "figs/uplift_ladder.pdf\n\n")

cat("pi uplift across the support ladder (%):\n")
summary_tbl |>
    filter(stat == "pi") |>
    transmute(species, population = comparison, level,
              biallelic = signif(biallelic, 6),
              multiallelic = signif(multiallelic, 6),
              `uplift %` = round(uplift_pct, 2),
              `% of L0` = round(share_of_L0_pct, 1)) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\ndxy uplift across the support ladder (%):\n")
summary_tbl |>
    filter(stat == "dxy") |>
    transmute(species, pair = comparison, level,
              biallelic = signif(biallelic, 6),
              multiallelic = signif(multiallelic, 6),
              `uplift %` = round(uplift_pct, 2),
              `% of L0` = round(share_of_L0_pct, 1)) |>
    as.data.frame() |>
    print(row.names = FALSE)

cat("\nuplift retained at the strictest level (L4), as a share of L0:\n")
summary_tbl |>
    filter(level == "L4") |>
    transmute(species, stat, comparison,
              `uplift L0 %` = round(uplift_L0, 2),
              `uplift L4 %` = round(uplift_pct, 2),
              `retained %` = round(share_of_L0_pct, 1)) |>
    as.data.frame() |>
    print(row.names = FALSE)
