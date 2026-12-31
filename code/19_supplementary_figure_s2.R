# Supplementary Figure S2: mobility limitation by sex, age and PREVENT risk
# Reads results/overlap_by_age.csv
# Writes the figure as PDF, PNG and TIFF files in figures

source("code/figure_functions.R")

cells <- fread("results/overlap_by_age.csv")
ages <- c("60 to 64", "65 to 69", "70 to 74", "75 to 79")
risks <- c("<7.5%", "7.5 to <15%", "15 to <25%", ">=25%")

# Size of the page and of the tiles, and the upper left corner of each tile
width <- 160
height <- 84
tile_width <- 15.6
tile_height <- 12
gap <- 1
top <- 66
panel_left <- c("Men" = 20, "Women" = 92)
cells[, left := panel_left[sex] + (match(risk_group, risks) - 1) * (tile_width + gap)]
cells[, upper_edge := top - (match(age_group, ages) - 1) * (tile_height + gap)]
cells[, counts := paste0(with_limitation, "/", with_commas(participants))]

# Tiles with fewer than 30 participants show the numbers only
large <- cells[participants >= 30]
small <- cells[participants < 30]
small[participants == 0, counts := "None"]
large[, white_text := percent >= 45]

low_color <- "#EEF2F7"
figure <- ggplot(cells) +
  geom_rect(
    data = large,
    aes(
      xmin = left, xmax = left + tile_width,
      ymin = upper_edge - tile_height, ymax = upper_edge, fill = percent
    )
  ) +
  geom_rect(
    data = small, fill = "white", colour = outline_grey, linewidth = 0.35,
    aes(
      xmin = left + 0.15, xmax = left + tile_width - 0.15,
      ymin = upper_edge - tile_height + 0.15, ymax = upper_edge - 0.15
    )
  ) +
  geom_text(
    data = large,
    aes(
      left + tile_width / 2, upper_edge - 4.4,
      label = sprintf("%.0f%%", percent), colour = white_text
    ),
    size = points(10.5), fontface = "bold", family = font
  ) +
  geom_text(
    data = large,
    aes(left + tile_width / 2, upper_edge - 8.9, label = counts, colour = white_text),
    size = points(8), family = font
  ) +
  geom_text(
    data = small,
    aes(left + tile_width / 2, upper_edge - tile_height / 2, label = counts),
    size = points(8), family = font, colour = dark_grey
  ) +
  scale_colour_manual(values = c("FALSE" = ink, "TRUE" = "white"), guide = "none") +
  scale_fill_gradient(low = low_color, high = navy, limits = c(5, 72), guide = "none")

# Headings of the two panels and names of the rows
column_middle <- (0:3) * (tile_width + gap) + tile_width / 2
risk_labels <- sub(">=", at_least, risks)
for (i in 1:2) {
  left <- panel_left[[i]]
  figure <- figure +
    add_text(left - 6, top + 14.1, c("A", "B")[i], 11, 0, "bold") +
    add_text(left - 0.2, top + 14, names(panel_left)[i], 9, 0, "bold") +
    add_text(
      left + (4 * tile_width + 3 * gap) / 2, top + 8.4,
      "PREVENT 10-year risk of total CVD"
    ) +
    add_text(left + column_middle, top + 3.4, risk_labels)
}
row_middle <- top - (0:3) * (tile_height + gap) - tile_height / 2
names_x <- panel_left[["Men"]] - 1.6
figure <- figure +
  add_text(names_x, row_middle, ages, hjust = 1) +
  add_text(names_x, top + 3.4, "Age, years", hjust = 1)

# Color scale, from 5% to 72%
bar_left <- 55
bar_width <- 50
bar_values <- c(10, 30, 50, 70)
figure <- figure +
  add_color_bar(low_color, navy, bar_left, bar_left + bar_width, 5.2, 7.6) +
  add_text(bar_left + bar_width * (bar_values - 5) / 67, 3, bar_values) +
  add_text(bar_left - 2, 6.4, "Mobility limitation, %", hjust = 1) +
  page(width, height)
save_figure(figure, "Supplementary Figure S2", width, height)
