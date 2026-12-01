# figure s3 — theta x missingness corner simulations
# figure 4 layout at 0/25/75% missing, 2n and 8n, plus theta_W and Tajima's D

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

script_dir <- tryCatch(
  dirname(rstudioapi::getActiveDocumentContext()$path),
  error = function(e) getwd()
)
here <- function(...) file.path(script_dir, ...)

source(here("figure_theme.R"))

MOD_DIR  <- here("..", "analyses", "robustness", "analysis")
fig_path <- here("figs", "FigureS3_corner.pdf")

##########
# load
##########
# pi_1pop and pi_2pop are different estimands (see 01_corner_arms.R)
stat_levels <- c("pi_1pop", "pi_2pop", "dxy", "thetaw", "tajimaD", "fst_hudson")
stat_labels <- c("pi", "pi[within]", "d[xy]", "theta[W]", "D[Tajima]", "F[ST]")
miss_levels <- c("0%", "25%", "75%")
col_levels  <- as.vector(outer(miss_levels, c("Diploid", "Octoploid"),
                               function(m, p) paste0(p, "\n", m, " missing")))

dat <- read_tsv(file.path(MOD_DIR, "corner_summary.tsv"), show_col_types = FALSE) |>
  mutate(
    stat   = factor(if_else(stat == "pi", paste0("pi_", config), stat),
                    levels = stat_levels, labels = stat_labels),
    ploidy = if_else(ploidy == 2, "Diploid", "Octoploid"),
    panel  = factor(paste0(ploidy, "\n", round(100 * miss_pct), "% missing"),
                    levels = col_levels)
  )

##########
# expectation lines
##########
# multiallelic-aware expectation, as in figure 4
th <- dat |>
  filter(estimator == "new_multi", !is.na(theoretical)) |>
  distinct(stat, panel, theta_nominal, theoretical)

stopifnot(nrow(th) == nrow(distinct(th, stat, panel, theta_nominal)))

##########
# plot
##########
fig <- ggplot(dat, aes(theta_nominal, mean, colour = estimator, group = estimator)) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 1.6) +
  geom_line(data = th,
            aes(x = theta_nominal, y = theoretical, linetype = "theoretical"),
            colour = "black", linewidth = 0.8, lineend = "butt",
            inherit.aes = FALSE) +
  facet_grid(stat ~ panel, scales = "free_y",
             labeller = labeller(stat = label_parsed)) +
  scale_x_log10(breaks = c(0.005, 0.025, 0.1), labels = c("0.005", "0.025", "0.1")) +
  scale_colour_manual(values = c(new = "#0F6F57", new_multi = "#A90264"),
                      labels = c(new = "biallelic", new_multi = "multiallelic"),
                      name = NULL) +
  scale_linetype_manual(values = c(theoretical = "42"), name = NULL) +
  labs(x = expression(theta == 4 * N[e] * mu),
       y = "Mean estimate") +
  theme_pixy(11) +
  theme(strip.text.x     = element_text(face = "plain", size = 10),
        strip.text.y     = element_text(angle = 0, face = "plain", size = 12),
        legend.key.width = unit(1.4, "lines"),
        axis.text.x      = element_text(angle = 45, hjust = 1, size = 8))

fig

pixy_save(fig, fig_path, width = 10, height = 8.5)
