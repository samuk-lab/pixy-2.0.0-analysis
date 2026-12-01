# figure 5 — empirical biallelic vs +multiallelic in anopheles (2n) and arenosa (4n)
# per-window pi/dxy/fst from biallelic-only vs --include_multiallelic_snps runs

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(purrr)
  library(ggplot2)
  library(ggh4x)        # facet_grid2: independent scales per panel
})

script_dir <- tryCatch(
  dirname(rstudioapi::getActiveDocumentContext()$path),
  error = function(e) getwd()
)
here <- function(...) file.path(script_dir, ...)

source(here("figure_theme.R"))

EMP_DIR  <- here("..", "analyses", "empirical-tests", "data", "aggregated")
ARMS_TSV <- here("..", "analyses", "empirical-tests", "config", "arms.tsv")

fig_dir  <- here("figs")
fig_path <- file.path(fig_dir, "Figure5_empirical.pdf")

# larger type than PIXY_BASE_SIZE, this figure only
FIG5_BASE_SIZE <- 19

##########
# load
##########
arms <- read_tsv(ARMS_TSV, show_col_types = FALSE) |>
  mutate(
    species_label = {
      parts <- str_split_fixed(species, "_", 2)
      sprintf("%s. %s", str_to_upper(str_sub(parts[, 1], 1, 1)), parts[, 2])
    }
  )

load_arm <- function(arm_id) {
  path <- file.path(EMP_DIR, paste0(arm_id, ".joined.tsv"))
  if (!file.exists(path)) {
    stop("missing aggregated TSV: ", path,
         "\nRun 07_compare.sbatch and sync data/aggregated/ before plotting.")
  }
  d <- read_tsv(path, show_col_types = FALSE) |> mutate(arm_id = arm_id)
  # colour = multiallelic sites / comparable sites (n_sites_dxy), from count_multi.sbatch
  mpath <- file.path(EMP_DIR, paste0(arm_id, ".multi_per_window.tsv"))
  if (file.exists(mpath)) {
    mc <- read_tsv(mpath, col_names = c("window_pos_1", "n_multi"),
                   show_col_types = FALSE)
    d <- d |>
      left_join(mc, by = "window_pos_1") |>
      mutate(
        n_multi    = replace_na(n_multi, 0),
        multi_dens = if_else(n_sites_dxy_multi > 0,
                             n_multi / n_sites_dxy_multi, NA_real_)
      )
  }
  d
}

raw <- map_dfr(arms$arm_id, load_arm) |>
  left_join(arms |> select(arm_id, species_label, ploidy), by = "arm_id") |>
  mutate(species_label = factor(species_label, levels = arms$species_label))

##########
# reshape
##########
# pi: avg_pi_<POP>_<variant>; pivot to (arm, pop, biallelic, multi)
pi_long <- raw |>
  select(species_label, chromosome, window_pos_1, multi_dens, starts_with("avg_pi_")) |>
  pivot_longer(
    cols          = starts_with("avg_pi_"),
    names_to      = c("pop", "variant"),
    names_pattern = "avg_pi_(.+)_(biallelic|multi)",
    values_to     = "value"
  ) |>
  pivot_wider(names_from = variant, values_from = value) |>
  mutate(statistic = "pi", group = pop) |>
  select(species_label, statistic, group, chromosome, window_pos_1, multi_dens, biallelic, multi)

dxy_long <- raw |>
  transmute(species_label,
            statistic = "dxy",
            group     = paste(pop1, pop2, sep = "-"),
            chromosome, window_pos_1, multi_dens,
            biallelic = dxy_biallelic,
            multi     = dxy_multi)

fst_long <- raw |>
  transmute(species_label,
            statistic = "fst",
            group     = paste(pop1, pop2, sep = "-"),
            chromosome, window_pos_1, multi_dens,
            biallelic = fst_biallelic,
            multi     = fst_multi)

long <- bind_rows(pi_long, dxy_long, fst_long) |>
  filter(is.finite(biallelic), is.finite(multi)) |>
  mutate(statistic = factor(statistic, levels = c("pi", "dxy", "fst")))

##########
# per-facet R^2 + slope
##########
fit_stats <- long |>
  group_by(species_label, statistic) |>
  summarise(
    n     = n(),
    r2    = cor(biallelic, multi)^2,
    slope = coef(lm(multi ~ biallelic))[2],
    .groups = "drop"
  ) |>
  mutate(label = sprintf("R^2 == %.4f", r2))

##########
# panel a: scatter
##########
stat_labeller <- as_labeller(
  c(pi = "pi", dxy = "d[xy]", fst = "F[ST]"),
  default = label_parsed
)

##########
# matched axes per panel
##########
# square range per panel so y = x sits at 45 degrees
panel_lims <- long |>
  group_by(species_label, statistic) |>
  summarise(lo = min(c(biallelic, multi), na.rm = TRUE),
            hi = max(c(biallelic, multi), na.rm = TRUE),
            .groups = "drop") |>
  mutate(pad = 0.04 * (hi - lo),
         lo  = lo - pad,
         hi  = hi + pad) |>
  select(species_label, statistic, lo, hi) |>
  pivot_longer(c(lo, hi), values_to = "v") |>
  transmute(species_label, statistic, biallelic = v, multi = v)

p_a <- ggplot(long, aes(biallelic, multi)) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  # force square range
  geom_blank(data = panel_lims, aes(biallelic, multi), inherit.aes = FALSE) +
  geom_point(aes(fill = multi_dens), alpha = 0.75, size = 2.5, shape = 21,
             color = "grey25", stroke = 0.2) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = "black", linewidth = 0.5) +
  scale_fill_viridis_c(name = "Prop.\nmultiallelic",
                         option = "viridis",
                         trans  = "sqrt",
                         breaks = c(0, 0.005, 0.02, 0.05),
                         guide = guide_colourbar(barwidth  = unit(0.6, "lines"),
                                                 barheight = unit(3.2, "lines"))) +
  geom_text(
    data = fit_stats,
    aes(x = -Inf, y = Inf, label = label),
    parse = TRUE, hjust = -0.1, vjust = 1.2,
    size = 3.4 * FIG5_BASE_SIZE / 14, inherit.aes = FALSE
  ) +
  facet_grid2(species_label ~ statistic,
              scales = "free", independent = "all",
              labeller = labeller(statistic = stat_labeller)) +
  labs(x = "Biallelic estimate",
       y = "Multiallelic estimate") +
  theme_pixy(FIG5_BASE_SIZE) +
  # aspect.ratio: facet_grid2(independent = "all") rejects coord_fixed()
  theme(aspect.ratio = 1,
        strip.text.x = element_text(hjust = 0.5, face = "plain",
                                    size = (FIG5_BASE_SIZE - 1) * 0.85 * 1.35),
        strip.text.y = element_text(face = "italic", angle = 270),
        legend.position      = "right",
        legend.direction     = "vertical",
        legend.title         = element_text(size = FIG5_BASE_SIZE - 4),
        legend.text          = element_text(size = FIG5_BASE_SIZE - 5),
        legend.margin        = margin(2, 3, 2, 3))

##########
# compose
##########

fig <- p_a

fig

pixy_save(fig, fig_path, width = 11, height = 7)
