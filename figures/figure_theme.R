# shared ggplot2 theme + palettes for the manuscript figures
# sourced by each figure script

suppressPackageStartupMessages({
  library(ggplot2)
  library(RColorBrewer)
})

##########
# global sizing
##########
PIXY_BASE_SIZE <- 14

##########
# global font
##########
# Lato ships the Greek glyphs for plotmath labels
PIXY_FONT <- "Lato"

##########
# theme
##########
theme_pixy <- function(base_size = PIXY_BASE_SIZE) {
  theme_bw(base_size = base_size, base_family = PIXY_FONT) +
    theme(
      panel.grid.minor = element_line(linewidth = 0.25, colour = "grey90"),
      panel.grid.major = element_line(linewidth = 0.25, colour = "grey90"),
      panel.border     = element_rect(linewidth = 0.4, colour = "grey40"),
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold", size = base_size),
      plot.title       = element_blank(),
      plot.subtitle    = element_blank(),
      plot.tag         = element_text(face = "bold", size = base_size + 2),
      legend.position  = "top",
      legend.title     = element_text(size = base_size - 1),
      legend.text      = element_text(size = base_size - 1),
      legend.key.size  = unit(0.7, "lines"),
      axis.title       = element_text(size = base_size),
      axis.text        = element_text(size = base_size - 1)
    )
}

##########
# font on text geoms
##########
# text geoms take the device font, not the theme; set family explicitly
update_geom_defaults("text",  list(family = PIXY_FONT))
update_geom_defaults("label", list(family = PIXY_FONT))
if (requireNamespace("ggrepel", quietly = TRUE)) {
  try(update_geom_defaults("text_repel",  list(family = PIXY_FONT)), silent = TRUE)
  try(update_geom_defaults("label_repel", list(family = PIXY_FONT)), silent = TRUE)
}

##########
# statistic palette
##########
.set1 <- brewer.pal(8, "Set1")
pixy_statistic_colors <- c(
  pi      = "#0F6F57",
  dxy     = "#3C3489",
  fst     = "#A90264",
  thetaw  = .set1[3],
  tajimaD = .set1[4]
)
pixy_statistic_labels <- c(
  pi      = "pi",
  dxy     = "d[xy]",
  fst     = "F[ST]",
  thetaw  = "theta[W]",
  tajimaD = "D[Tajima]"
)
scale_colour_pixy_statistic <- function(...) {
  scale_colour_manual(
    values = pixy_statistic_colors,
    labels = function(x) parse(text = pixy_statistic_labels[x]),
    name   = "Statistic",
    ...
  )
}

##########
# output helper
##########
pixy_save <- function(plot, path, width = 7, height = 5) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  ggsave(path, plot, width = width, height = height, device = cairo_pdf)
  message("Saved ", path)
}
