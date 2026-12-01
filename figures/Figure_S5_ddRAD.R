# figure s5 — worked example: pixy on in-silico ddRAD data (multiallelic mode)
# (a) window error by window size, (b) pooled loci vs whole chromosome, (c) pooled Tajima's D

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
fig_path <- here("figs", "FigureS5_ddrad.pdf")

S5_BASE_SIZE <- 11
species_colors <- c("Anopheles gambiae" = "#1B9E77", "Arabidopsis arenosa" = "#7570B3")
species_names  <- c("Anopheles gambiae" = "A. gambiae", "Arabidopsis arenosa" = "A. arenosa")
pair_labels <- c(ecoRI_mspI = "EcoRI/MspI", pstI_mspI = "PstI/MspI")
stat_labels <- c(pi = "pi", dxy = "d[xy]", fst = "F[ST]")

##########
# panel a: per-window error
##########
window_error <- read_tsv(file.path(MOD_DIR, "rad_window_error_overall.tsv"), show_col_types = FALSE) |>
  filter(mode == "multi") |>
  mutate(scale = factor(scale, levels = c("w10000", "w100000", "w1000000"),
                        labels = c("10 kb", "100 kb", "1 Mb")),
         stat = factor(stat_labels[stat], levels = stat_labels),
         pair = pair_labels[dataset])

p_window <- ggplot(window_error, aes(scale, 100 * median_abs_err, colour = species, shape = pair,
                                     group = interaction(species, dataset))) +
  geom_linerange(aes(ymin = 100 * q25_abs_err, ymax = 100 * q75_abs_err),
                 position = position_dodge(width = 0.6), linewidth = 0.6) +
  geom_point(position = position_dodge(width = 0.6), size = 2.2) +
  facet_wrap(~stat, labeller = label_parsed) +
  scale_colour_manual(values = species_colors, labels = species_names, name = NULL) +
  scale_shape_manual(values = c("EcoRI/MspI" = 16, "PstI/MspI" = 17), name = NULL) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Window size", y = "Error of the ddRAD\nwindow estimate (%)") +
  guides(colour = guide_legend(order = 1,
                               theme = theme(legend.text = element_text(face = "italic"))),
         shape = guide_legend(order = 2)) +
  theme_pixy(S5_BASE_SIZE) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.text = element_text(face = "plain", size = S5_BASE_SIZE + 1))

##########
# panel b: pooled loci vs chromosome
##########
footprint <- read_tsv(file.path(MOD_DIR, "rad_footprint.tsv"), show_col_types = FALSE) |>
  filter(mode == "multi") |>
  mutate(pair = factor(pair_labels[dataset], levels = rev(pair_labels)),
         stat = factor(stat, levels = c("pi", "dxy")))

# squares/diamonds, distinct from panel a's enzyme shapes
p_footprint <- ggplot(footprint, aes(footprint_diff_pct, pair, colour = species, shape = stat)) +
  geom_vline(xintercept = 0, linewidth = 0.4, colour = "grey30") +
  geom_point(size = 2.4, position = position_jitter(height = 0.12, width = 0, seed = 1)) +
  scale_colour_manual(values = species_colors, guide = "none") +
  scale_shape_manual(values = c(pi = 15, dxy = 5), name = NULL,
                     labels = c(pi = expression(pi), dxy = expression(d[xy]))) +
  labs(x = "ddRAD loci vs whole chromosome (%)", y = NULL) +
  theme_pixy(S5_BASE_SIZE) +
  theme(panel.grid.minor = element_blank())

##########
# panel c: tajima's d over 17.5 kb
##########
arm_labels <- c(contiguous = "one locus,\nno recombination",
                contiguous_rec = "one locus,\nrecombining",
                dispersed = "50 dispersed\nloci, pooled")

pooled_d <- read_tsv(file.path(MOD_DIR, "pooled_d_summary.tsv"), show_col_types = FALSE) |>
  filter(mode == "multi") |>
  mutate(arm = factor(arm_labels[arm], levels = rev(arm_labels)))

p_tajima <- ggplot(pooled_d, aes(mean_D, arm)) +
  # nominal two-sided 5% limits
  annotate("rect", xmin = -1.96, xmax = 1.96, ymin = -Inf, ymax = Inf, fill = "grey88") +
  geom_vline(xintercept = 0, linewidth = 0.4, colour = "grey30") +
  geom_linerange(aes(xmin = q025_D, xmax = q975_D), linewidth = 1) +
  geom_point(size = 2.4) +
  labs(x = "Tajima's D (mean, central 95% of replicates)", y = NULL) +
  theme_pixy(S5_BASE_SIZE) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())

##########
# compose
##########
fig <- p_window / (p_footprint | p_tajima) +
  plot_layout(heights = c(1.15, 1)) +
  plot_annotation(tag_levels = "a")   # tag styling comes from theme_pixy

fig

pixy_save(fig, fig_path, width = 9.5, height = 7)
