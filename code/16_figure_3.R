# Figure 3: observed 10-year mortality by PREVENT risk and degree of difficulty
# Reads results/observed_risks.csv
# Writes the figure as PDF, PNG and TIFF files in figures

source("code/figure_functions.R")

cells <- fread("results/observed_risks.csv")
cells[, percent := 100 * estimate]

# A dagger marks 5 to 9 deaths; no percentage is shown when fewer than 5 deaths occurred
cells[, label := sprintf("%.1f%%", percent)]
cells[deaths < 10, label := paste0(label, dagger)]
cells[deaths < 5, label := "NR"]
cells[deaths < 5, percent := NA]
cells[, white_text := !is.na(percent) & percent >= 20]

# Size of the page and of the tiles, and the upper left corner of each tile
width <- 178
height <- 94
tile_width <- 16.6
tile_height <- 13
gap <- 1
top <- 76
panel_left <- c(cardiovascular_death = 25.5, noncardiovascular_death = 103.5)
column_left <- c(
  "<7.5%" = 0,
  "7.5% to <15%" = tile_width + gap,
  ">=15%" = 2 * (tile_width + gap),
  "All" = 3 * (tile_width + gap) + 1.6
)
row_top <- c(
  "None" = 0,
  "Some" = tile_height + gap,
  "Severe" = 2 * (tile_height + gap),
  "Any" = 3 * (tile_height + gap) + 1.6
)
cells[, left := panel_left[outcome] + column_left[risk_group]]
cells[, upper_edge := top - row_top[degree]]

# The color follows the square root of the percentage, from 1% to 34%
highest <- 34
shown <- cells[!is.na(percent)]
hidden <- cells[is.na(percent)]
figure <- ggplot(cells) +
  geom_rect(
    data = shown,
    aes(
      xmin = left, xmax = left + tile_width,
      ymin = upper_edge - tile_height, ymax = upper_edge, fill = sqrt(percent)
    )
  ) +
  geom_rect(
    data = hidden, fill = "white", colour = outline_grey, linewidth = 0.35,
    aes(
      xmin = left + 0.15, xmax = left + tile_width - 0.15,
      ymin = upper_edge - tile_height + 0.15, ymax = upper_edge - 0.15
    )
  ) +
  geom_text(
    aes(left + tile_width / 2, upper_edge - 4.7, label = label, colour = white_text),
    size = points(10.5), fontface = "bold", family = font
  ) +
  geom_text(
    aes(
      left + tile_width / 2, upper_edge - 9.6,
      label = paste0(deaths, "/", with_commas(participants)), colour = white_text
    ),
    size = points(8), family = font
  ) +
  scale_colour_manual(values = c("FALSE" = ink, "TRUE" = "white"), guide = "none") +
  scale_fill_gradient(low = cream, high = brick, limits = sqrt(c(1, highest)), guide = "none")

# Headings of the two panels
column_labels <- c("<7.5%", "7.5 to <15%", paste0(at_least, "15%"), "All")
titles <- c(
  cardiovascular_death = "Death from cardiovascular causes",
  noncardiovascular_death = "Death from other causes"
)
for (outcome in names(panel_left)) {
  left <- panel_left[[outcome]]
  figure <- figure +
    add_text(left + column_left + tile_width / 2, top + 3.3, column_labels) +
    add_text(
      left + (3 * tile_width + 2 * gap) / 2, top + 8.2,
      "PREVENT 10-year risk of total CVD"
    ) +
    add_text(left - 0.2, top + 14, titles[[outcome]], 9, 0, "bold")
}
row_labels <- c("No limitation", "Some\ndifficulty", "Severe\ndifficulty", "Any\nlimitation")
figure <- figure +
  add_text(23.5, top - row_top - tile_height / 2, row_labels, hjust = 1) +
  add_text(unname(panel_left) - 6, top + 14.1, c("A", "B"), 11, 0, "bold")

# Color scale under both panels
bar_left <- 62
bar_width <- 54
bar_values <- c(2, 5, 10, 20, 30)
bar_position <- bar_left +
  bar_width * (sqrt(bar_values) - sqrt(1)) / (sqrt(highest) - sqrt(1))
figure <- figure +
  add_color_bar(cream, brick, bar_left, bar_left + bar_width, 5.6, 8.2) +
  add_line(bar_position, bar_position, 5.6, 8.2, color = "white", width = 0.25) +
  add_text(bar_position, 3.3, paste0(bar_values, "%")) +
  add_text(bar_left + bar_width / 2, 10.9, "10-year mortality") +
  page(width, height)
save_figure(figure, "Figure 3", width, height)
