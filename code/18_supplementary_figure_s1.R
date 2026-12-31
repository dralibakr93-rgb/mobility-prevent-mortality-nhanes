# Supplementary Figure S1: missing values by survey cycle
# Reads results/missing_by_cycle.csv
# Writes the figure as PDF, PNG and TIFF files in figures

source("code/figure_functions.R")

cells <- fread("results/missing_by_cycle.csv")
cycles <- sort(setdiff(unique(cells$cycle), "All"))

# Variables from top to bottom, in two blocks
inputs <- c(
  "Estimated GFR", "Total cholesterol", "HDL cholesterol", "Systolic blood pressure",
  "Body mass index", "Mobility questions", "Blood pressure medication", "Current smoking",
  "Diabetes", "Statin use", "At least 1 PREVENT input"
)
covariates <- c(
  "Family income", "Depressive symptoms (PHQ-9)", "Chronic lung disease", "Arthritis",
  "Cancer history", "Education", "Smoking history"
)
any_input <- "At least 1 PREVENT input"

cells[, percent := 100 * missing / participants]
cells[, label := sprintf("%.1f", percent)]
cells[percent < 0.05, label := "<0.1"]
cells[missing == 0, label := "0"]
cells[is.na(missing), label := "NA"]

# Size of the page and of the tiles, in millimeters
width <- 178
row_height <- 5.7
tile_width <- 12.2
gap <- 0.7
first_column <- 45
heading_height <- 6.6
height <- 18 + 2 * heading_height + 18 * row_height + 2.5 + 14
block_1 <- height - 18
rows_1 <- block_1 - heading_height
block_2 <- rows_1 - length(inputs) * row_height - 2.5
rows_2 <- block_2 - heading_height
row_top <- c(
  setNames(rows_1 - (seq_along(inputs) - 1) * row_height, inputs),
  setNames(rows_2 - (seq_along(covariates) - 1) * row_height, covariates)
)
column_left <- setNames(first_column + (0:7) * (tile_width + gap), cycles)
column_left["All"] <- first_column + 8 * (tile_width + gap) + 1.8
cells[, left := column_left[cycle]]
cells[, top := row_top[variable]]
cells[, face := ifelse(variable == any_input | cycle == "All", "bold", "plain")]

low_color <- "#F4F3F0"
high_color <- "#86A3C8"
figure <- ggplot(cells) +
  geom_rect(
    data = cells[!is.na(percent)],
    aes(
      xmin = left, xmax = left + tile_width,
      ymin = top - row_height + gap, ymax = top, fill = percent
    )
  ) +
  geom_rect(
    data = cells[is.na(percent)], fill = "white", colour = outline_grey, linewidth = 0.3,
    aes(
      xmin = left + 0.12, xmax = left + tile_width - 0.12,
      ymin = top - row_height + gap + 0.12, ymax = top - 0.12
    )
  ) +
  geom_text(
    aes(left + tile_width / 2, top - (row_height - gap) / 2, label = label, fontface = face),
    size = points(8), family = font, colour = ink
  ) +
  scale_fill_gradient(low = low_color, high = high_color, limits = c(0, 14), guide = "none")

# Row names, column names and totals
row_middle <- row_top - (row_height - gap) / 2
totals <- cells[cycle == "All"]
figure <- figure +
  add_text(
    first_column - 2, row_middle, names(row_top), hjust = 1,
    face = ifelse(names(row_top) == any_input, "bold", "plain")
  ) +
  add_text(
    177, totals$top - (row_height - gap) / 2,
    paste0(with_commas(totals$missing), "/", with_commas(totals$participants)), hjust = 1,
    face = ifelse(totals$variable == any_input, "bold", "plain")
  ) +
  annotate(
    "rect", xmin = first_column - 0.5, xmax = column_left[["All"]] + tile_width + 0.5,
    ymin = row_top[[any_input]] - row_height + gap - 0.45, ymax = row_top[[any_input]] + 0.45,
    fill = NA, colour = "black", linewidth = 0.7
  ) +
  add_text(
    0.5, c(block_1, block_2) - heading_height / 2 + 0.3,
    c(
      "Adults without cardiovascular disease: PREVENT inputs and mobility",
      "Analyzed participants: covariates"
    ),
    8.5, 0, "bold"
  ) +
  add_text(
    column_left + tile_width / 2, height - 13,
    c(sub("-", "\nto ", cycles), "All\ncycles"),
    face = c(rep("plain", 8), "bold")
  ) +
  add_text(177, height - 13, "Missing/n", hjust = 1, face = "bold") +
  add_text(first_column + (8 * tile_width + 7 * gap) / 2, height - 4.5, "NHANES cycle", 8.5) +
  add_line(
    column_left[["All"]] - 1.25, column_left[["All"]] - 1.25,
    height - 9, rows_2 - 7 * row_height + gap, color = line_grey
  )

# Color scale
bar_left <- first_column + 20
bar_width <- 60
bar_values <- seq(0, 14, by = 2)
figure <- figure +
  add_color_bar(low_color, high_color, bar_left, bar_left + bar_width, 5.4, 7.8) +
  add_text(bar_left + bar_width * bar_values / 14, 3.2, bar_values) +
  add_text(bar_left - 2, 6.6, "Missing, %", hjust = 1) +
  page(width, height)
save_figure(figure, "Supplementary Figure S1", width, height)
