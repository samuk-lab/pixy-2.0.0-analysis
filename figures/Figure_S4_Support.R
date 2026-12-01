# figure s4 — depth and read support for multiallelic calls in the empirical datasets
# (a) depth per sample, (b) copies per additional allele, (c) uplift vs required support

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
fig_path <- here("figs", "FigureS4_support.pdf")

S4_BASE_SIZE <- 11
species_labels <- c("Anopheles gambiae"   = "italic('A. gambiae')",
                    "Arabidopsis arenosa" = "italic('A. arenosa')")
arm_species <- c(anopheles = "Anopheles gambiae", arenosa = "Arabidopsis arenosa")
# dxy comparisons drawn in grey
pop_colors <- c(BFS = "#1B9E77", KES = "#D95F02", SPI = "#7570B3", TRE = "#E7298A",
                "BFS-KES" = "grey25", "SPI-TRE" = "grey25")
species_factor <- function(x) factor(species_labels[x], levels = species_labels)

##########
# panel a: depth per sample
##########
depth <- read_tsv(file.path(MOD_DIR, "depth_per_sample_table.tsv"), show_col_types = FALSE) |>
  arrange(species, population, mean_dp) |>
  mutate(sample = factor(sample, levels = sample), species = species_factor(species))

p_depth <- ggplot(depth, aes(mean_dp, sample, colour = population)) +
  # DP >= 5 genotype filter
  geom_vline(xintercept = 5, linetype = "42", linewidth = 0.5) +
  geom_linerange(aes(xmin = q25_dp, xmax = q75_dp), linewidth = 0.6) +
  geom_point(size = 1.6) +
  facet_wrap(~species, scales = "free", labeller = label_parsed) +
  scale_colour_manual(values = pop_colors, guide = "none") +
  scale_x_continuous(limits = c(0, NA)) +
  labs(x = "Depth per sample (mean, interquartile range)", y = NULL) +
  theme_pixy(S4_BASE_SIZE) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        strip.text = element_text(face = "plain"))

##########
# panel b: allele copies
##########
copies <- read_tsv(file.path(MOD_DIR, "support_by_copies.tsv"), show_col_types = FALSE) |>
  mutate(species = species_factor(arm_species[arm]),
         copies_bin = factor(copies_bin, levels = c("1", "2", "3", "4", "5", "6+")))

p_copies <- ggplot(copies, aes(copies_bin, 100 * frac)) +
  geom_col(fill = "grey45", width = 0.75) +
  facet_wrap(~species, labeller = label_parsed) +
  labs(x = "Copies of the additional allele in the sample", y = "Additional alleles (%)") +
  theme_pixy(S4_BASE_SIZE) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        strip.text = element_text(face = "plain"))

##########
# panel c: uplift vs support
##########
level_labels <- c(L0 = "none",
                  L1 = "≥ 2 reads\nper individual",
                  L2 = "≥ 2 copies",
                  L3 = "≥ 2 individuals",
                  L4 = "≥ 2 individuals,\n≥ 2 reads each")

ladder <- read_tsv(file.path(MOD_DIR, "uplift_ladder_summary.tsv"), show_col_types = FALSE) |>
  mutate(species = species_factor(species),
         level = factor(level_labels[level], levels = level_labels),
         stat = factor(stat, levels = c("pi", "dxy"), labels = c("pi", "d[xy]")))

p_ladder <- ggplot(ladder, aes(level, uplift_pct, colour = comparison, group = comparison)) +
  geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey30") +
  geom_line(linewidth = 0.6) +
  geom_point(size = 2) +
  facet_grid(stat ~ species, labeller = label_parsed) +
  scale_colour_manual(values = pop_colors, name = NULL, breaks = c("BFS", "KES", "SPI", "TRE")) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Support required of each additional allele",
       y = "Increase with multiallelic sites (%)") +
  theme_pixy(S4_BASE_SIZE) +
  theme(axis.text.x = element_text(size = S4_BASE_SIZE - 3.5, lineheight = 0.9),
        panel.grid.minor = element_blank(),
        strip.text.x = element_text(face = "plain"),
        strip.text.y = element_text(angle = 0, face = "plain", size = S4_BASE_SIZE + 1))

##########
# compose
##########
fig <- (p_depth | p_copies) / p_ladder +
  plot_layout(heights = c(1, 1.5)) +
  plot_annotation(tag_levels = "a")   # tag styling comes from theme_pixy

fig

pixy_save(fig, fig_path, width = 9, height = 8.5)
