# Figure 1: selection of the participants
# Reads results/participant_flow.csv and results/deaths_by_group.csv
# Writes the figure as PDF, PNG and TIFF files in figures

source("code/figure_functions.R")

flow <- fread("results/participant_flow.csv")
groups <- fread("results/deaths_by_group.csv")[variable == "limitation"]
left <- flow$participants
removed <- -diff(left)

add_box <- function(x, y, width, height, label) {
  list(
    annotate(
      "rect", xmin = x - width / 2, xmax = x + width / 2,
      ymin = y - height / 2, ymax = y + height / 2,
      fill = "white", colour = "black", linewidth = 0.35
    ),
    annotate(
      "text", x = x, y = y, label = label, size = points(8.1),
      family = font, colour = "black", lineheight = 1.05
    )
  )
}

add_arrow <- function(x, y, xend, yend) {
  annotate(
    "segment", x = x, y = y, xend = xend, yend = yend, linewidth = 0.35,
    arrow = arrow(length = unit(1.6, "mm"), type = "closed")
  )
}

kept_labels <- c(
  sprintf(
    "NHANES 2003 to 2018, examined\nand aged 60 to 79 years (n = %s)",
    with_commas(left[1])
  ),
  sprintf("No history of cardiovascular\ndisease (n = %s)", with_commas(left[2])),
  sprintf("PREVENT inputs complete\n(n = %s)", with_commas(left[3])),
  sprintf("Inputs within the PREVENT ranges\n(n = %s)", with_commas(left[4])),
  sprintf(
    "Analyzed (n = %s)\n%s with and %s without mobility limitation",
    with_commas(left[6]),
    with_commas(groups[level == "1", participants]),
    with_commas(groups[level == "0", participants])
  )
)
removed_labels <- c(
  sprintf(
    "Cardiovascular disease reported\nor history unknown (n = %s)",
    with_commas(removed[1])
  ),
  sprintf("At least 1 PREVENT input missing\n(n = %s)", with_commas(removed[2])),
  sprintf("At least 1 input outside the\nPREVENT ranges (n = %s)", with_commas(removed[3])),
  sprintf(
    paste0(
      "Not eligible for mortality linkage\nor height missing (n = %s)\n",
      "Mobility not classifiable (n = %s)"
    ),
    with_commas(removed[4]), with_commas(removed[5])
  )
)

# Boxes of the participants who stay, from top to bottom, and of those removed at each step
kept_y <- c(94, 71, 48, 25, 5)
kept_height <- c(11, 11, 11, 11, 12)
removed_y <- c(82.5, 59.5, 36.5, 15)
removed_height <- c(10, 10, 10, 13)

figure <- ggplot() + xlim(0, 100) + ylim(-2, 101) + theme_void()
for (i in 1:5) {
  figure <- figure + add_box(30, kept_y[i], 50, kept_height[i], kept_labels[i])
}
for (i in 1:4) {
  bottom <- kept_y[i] - kept_height[i] / 2
  next_top <- kept_y[i + 1] + kept_height[i + 1] / 2
  figure <- figure +
    add_arrow(30, bottom, 30, next_top) +
    add_box(79, removed_y[i], 40, removed_height[i], removed_labels[i]) +
    add_arrow(30, removed_y[i], 59, removed_y[i])
}
save_figure(figure, "Figure 1", 150, 125)
