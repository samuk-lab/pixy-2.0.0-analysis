# figure s6 — pixy estimates as the ddRAD data are degraded (multiallelic mode)
# (a) pooled pi/dxy, (b) mean window fst vs snps per window; both vs undegraded data

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

script_dir <- tryCatch(
  dirname(rstudioapi::getActiveDocumentContext()$path),
  error = function(e) getwd()
)
here <- function(...) file.path(script_dir, ...)

source(here("figure_theme.R"))

MOD_DIR  <- here("..", "analyses", "robustness", "analysis")
fig_path <- here("figs", "FigureS6_degrade.pdf")

S6_BASE_SIZE <- 11
species_colors <- c("Anopheles gambiae" = "#1B9E77", "Arabidopsis arenosa" = "#7570B3")
species_names  <- c("Anopheles gambiae" = "A. gambiae", "Arabidopsis arenosa" = "A. arenosa")
pair_labels   <- c(ecoRI_mspI = "EcoRI/MspI", pstI_mspI = "PstI/MspI")
ladder_labels <- c(sites = "sites removed at random", loci = "whole loci removed")
scale_labels  <- c(locus = "per locus", w100000 = "100 kb", w1000000 = "1 Mb")

degrade <- read_tsv(file.path(MOD_DIR, "rad_degrade_error.tsv"), show_col_types = FALSE) |>
  filter(mode == "multi", ladder %in% names(ladder_labels)) |>
  mutate(ladder = factor(ladder_labels[ladder], levels = ladder_labels))

##########
# panel a: pooled pi and dxy
##########
# pooled estimate is window-independent; averaged over pi (2 pops) and dxy
pooled <- degrade |>
  filter(scale == "locus", stat != "fst") |>
  group_by(species, dataset, ladder, level) |>
  summarise(bias = mean(mean_pooled_bias), sd = sqrt(mean(sd_pooled^2)), .groups = "drop") |>
  mutate(kept = factor(paste0(100 * as.numeric(level), "%"),
                       levels = c("75%", "50%", "25%", "10%", "5%")),
         pair = pair_labels[dataset])

p_pooled <- ggplot(pooled, aes(kept, 100 * bias, colour = species, shape = pair,
                               group = interaction(species, dataset))) +
  geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey30") +
  geom_linerange(aes(ymin = 100 * (bias - sd), ymax = 100 * (bias + sd)),
                 position = position_dodge(width = 0.6), linewidth = 0.6) +
  geom_point(position = position_dodge(width = 0.6), size = 2.2) +
  facet_wrap(~ladder) +
  scale_colour_manual(values = species_colors, labels = species_names, name = NULL) +
  scale_shape_manual(values = c("EcoRI/MspI" = 16, "PstI/MspI" = 17), name = NULL) +
  labs(x = "Share of the ddRAD data retained", y = "Change in the pooled\nestimate (%)") +
  guides(colour = guide_legend(order = 1,
                               theme = theme(legend.text = element_text(face = "italic"))),
         shape = guide_legend(order = 2)) +
  theme_pixy(S6_BASE_SIZE) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.text = element_text(face = "plain"))

##########
# panel b: window fst vs snps
##########
fst <- degrade |>
  filter(stat == "fst") |>
  mutate(scale = factor(scale_labels[scale], levels = scale_labels))

p_fst <- ggplot(fst, aes(median_sites, 100 * mean_window_bias, colour = species, shape = scale)) +
  geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey30") +
  geom_point(size = 2) +
  facet_wrap(~ladder) +
  scale_x_log10() +
  scale_colour_manual(values = species_colors, guide = "none") +
  scale_shape_manual(values = c("per locus" = 1, "100 kb" = 2, "1 Mb" = 0), name = NULL) +
  labs(x = "SNPs per window (median)",
       y = expression(atop("Change in mean", "window " * F[ST] * " (%)"))) +
  theme_pixy(S6_BASE_SIZE) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "plain"))

##########
# compose
##########
fig <- p_pooled / p_fst +
  plot_annotation(tag_levels = "a")   # tag styling comes from theme_pixy

fig

pixy_save(fig, fig_path, width = 8.5, height = 6.5)
