# Colors, text and drawing functions shared by the figure scripts
# Positions are in millimeters, so a figure prints at the size at which it is drawn

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(grid)
})

navy <- "#1F3A5F"
brick <- "#A93226"
cream <- "#FFF5EC"
overall_band <- "#FBECE5"
ink <- "#1A1A1A"
dark_grey <- "#5E5C57"
line_grey <- "#7C7A75"
pale_grey <- "#CFCCC6"
outline_grey <- "#C9C8C4"
font <- "Liberation Sans"

# Symbols that a plain-text script cannot hold, by their character number
dagger <- intToUtf8(8224)
at_least <- intToUtf8(8805)
minus_sign <- intToUtf8(8722)

# ggplot2 measures text in millimeters; this converts from points
points <- function(size) size / ggplot2::.pt

with_commas <- function(x) format(x, big.mark = ",", trim = TRUE)

# Estimate with its interval, such as 1.77 (1.30 to 2.39)
with_interval <- function(estimate, lower, upper, digits = 2) {
  number <- paste0("%.", digits, "f")
  sprintf(paste0(number, " (", number, " to ", number, ")"), estimate, lower, upper)
}

add_text <- function(x, y, label, size = 8, hjust = 0.5, face = "plain", color = ink) {
  annotate(
    "text", x = x, y = y, label = label, size = points(size), hjust = hjust,
    fontface = face, colour = color, family = font, lineheight = 0.95
  )
}

add_line <- function(x, xend, y, yend, color = ink, width = 0.35, type = "solid") {
  annotate(
    "segment", x = x, xend = xend, y = y, yend = yend,
    colour = color, linewidth = width, linetype = type
  )
}

add_rectangle <- function(xmin, xmax, ymin, ymax, fill) {
  annotate("rect", xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill)
}

# Empty page of a given size in millimeters
page <- function(width, height) {
  list(
    scale_x_continuous(limits = c(0, width), expand = c(0, 0)),
    scale_y_continuous(limits = c(0, height), expand = c(0, 0)),
    coord_fixed(clip = "off"),
    theme_void(base_family = font)
  )
}

# Horizontal color scale from low to high
add_color_bar <- function(low, high, xmin, xmax, ymin, ymax) {
  colors <- scales::seq_gradient_pal(low, high, "Lab")(seq(0, 1, length.out = 400))
  annotation_raster(matrix(colors, nrow = 1), xmin, xmax, ymin, ymax, interpolate = TRUE)
}

# Interval lines with end marks and a square at the estimate
# data holds x, x_low, x_high, y and the side of the square, all in millimeters
add_intervals <- function(data, color, end_mark, width) {
  list(
    geom_segment(
      data = data, aes(x = x_low, xend = x_high, y = y, yend = y),
      colour = color, linewidth = width
    ),
    geom_tile(data = data, aes(x, y, width = side, height = side), fill = color),
    geom_segment(
      data = data, aes(x = x_low, xend = x_low, y = y - end_mark, yend = y + end_mark),
      colour = color, linewidth = width
    ),
    geom_segment(
      data = data, aes(x = x_high, xend = x_high, y = y - end_mark, yend = y + end_mark),
      colour = color, linewidth = width
    )
  )
}

# PDF and TIFF files for printing and a PNG file for the screen
save_figure <- function(plot, name, width, height) {
  file <- function(extension) file.path("figures", paste0(name, ".", extension))
  ggsave(file("pdf"), plot, width = width, height = height, units = "mm", device = cairo_pdf)
  ggsave(
    file("png"), plot, width = width, height = height, units = "mm",
    dpi = 400, bg = "white", device = ragg::agg_png
  )
  ggsave(
    file("tiff"), plot, width = width, height = height, units = "mm",
    dpi = 600, bg = "white", compression = "lzw", device = ragg::agg_tiff
  )
}
