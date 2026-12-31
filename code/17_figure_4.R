# Figure 4: hazard ratios with further adjustment, in subgroups and in sensitivity analyses,
# with the primary model last
# Reads the hazard ratio files in results
# Writes the figure as PDF, PNG and TIFF files in figures

source("code/figure_functions.R")

files <- c("main_models", "subgroups_and_sensitivity", "time_and_period", "selection_and_overlap")
estimates <- rbindlist(lapply(files, function(file) {
  fread(file.path("results", paste0(file, ".csv")))
}))
estimates <- estimates[term == "limitation"]
estimates <- estimates[, .(analysis, outcome, participants, deaths, hr, lower, upper, se)]

# The standard error of an imputed result is taken from its interval; it only sets the marker size
imputed <- fread("results/multiple_imputation.csv")
imputed[, analysis := paste0(model, ", imputed, ", tolower(sample))]
imputed[, se := (log(upper) - log(lower)) / (2 * 1.98)]
estimates <- rbind(estimates, imputed[, names(estimates), with = FALSE])

# Rows of the figure: heading, name of the analysis in the results, and label
section <- function(heading, ...) {
  labels <- c(...)
  data.table(heading = heading, analysis = names(labels), label = unname(labels))
}
layout <- rbind(
  section(
    "Adjustment",
    "Age and sex only, all eligible adults" = "Age and sex, all eligible adults",
    "Age and sex only" = "Age and sex, without PREVENT",
    "Body mass index added" = "Primary model and BMI",
    "Primary model, Model 2 participants" = "Primary model, Model 2 sample",
    "Model 2" = "Model 2",
    "Model 2, imputed, all cycles" = "Model 2, imputed covariates",
    "Primary model, Model 3 participants" = "Primary model, Model 3 sample",
    "Model 2, Model 3 participants" = "Model 2, Model 3 sample",
    "Model 3" = "Model 3",
    "Model 3, imputed, cycles 2005 to 2018" = "Model 3, imputed covariates"
  ),
  section(
    "Subgroup",
    "Men" = "Men",
    "Women" = "Women",
    "Age 60 to 69 years" = "Age 60 to 69 years",
    "Age 70 to 79 years" = "Age 70 to 79 years",
    "Never smoked" = "Never smoked",
    "Former or current smoking" = "Former or current smoking"
  ),
  section(
    "Excluded because of illness or treatment",
    "Arthritis excluded" = "Arthritis",
    "Limitation from musculoskeletal causes only excluded" = "Musculoskeletal causes only",
    "Cancer excluded" = "Cancer",
    "Chronic lung disease excluded" = "Chronic lung disease",
    "Hospital stay in past year excluded" = "Hospital stay in past year",
    "Cancer, lung disease or hospital stay excluded" = "All three illness groups",
    "Statin use excluded" = "Statin use"
  ),
  section(
    "Follow-up time",
    "First 5 years only" = "First 5 years only",
    "First 10 years only" = "First 10 years only",
    "First 2 years excluded" = "First 2 years excluded",
    "First 5 years excluded" = "First 5 years excluded"
  ),
  section(
    "Survey cycle",
    "Survey cycle added" = "Cycle added to the model",
    "Cycles 2011 to 2014 excluded" = "2011 to 2014 excluded",
    "Cycles 2003 to 2010" = "2003 to 2010 only",
    "Cycles 2011 to 2018" = "2011 to 2018 only",
    "Cycles 2003 to 2008, first 10 years" = "2003 to 2008, first 10 years"
  ),
  section(
    "Selection, reference risk and causes",
    "Any body mass index" = "Any BMI included",
    "Inputs outside the PREVENT ranges set to the limit" = "Inputs set to PREVENT limits",
    "Weighted for the chance of being analyzed" = "Weighted for selection",
    "PREVENT risk of ASCVD" = "PREVENT risk of ASCVD",
    "PREVENT risk of heart failure" = "PREVENT risk of heart failure",
    "Age as the time scale" = "Age as the time scale",
    "Diabetes and kidney deaths counted as cardiovascular" = "Wider cardiovascular definition"
  )
)

# Vertical positions: each section starts with its heading, on a line of its own
width <- 178
row_height <- 4.35
headings <- unique(layout$heading)
layout[, section_number := match(heading, headings)]
layout[, line := .I + section_number]
heading_line <- layout[, .(line = min(line) - 1), by = heading]
n_lines <- max(layout$line)
height <- 14 + n_lines * row_height + 1.5 + 6.4 + 10.5
table_top <- height - 14
layout[, y := table_top - (line - 0.5) * row_height]
heading_line[, y := table_top - (line - 0.5) * row_height - 0.15]
overall_y <- table_top - n_lines * row_height - 1.5 - 3.2

# Horizontal positions of the two panels; hazard ratios are on a log scale
panels <- data.table(
  outcome = c("cardiovascular_death", "noncardiovascular_death"),
  title = c("Cardiovascular death", "Noncardiovascular death"),
  left = c(66, 129),
  right = c(91, 154),
  deaths_x = c(64, 127),
  hr_x = c(115, 177.8)
)
limits <- log(c(0.77, 4.1))
axis_position <- function(outcome, hr) {
  i <- match(outcome, panels$outcome)
  left <- panels$left[i]
  right <- panels$right[i]
  left + (log(hr) - limits[1]) / diff(limits) * (right - left)
}

place <- function(data) {
  data[, beyond_axis := upper > exp(limits[2])]
  data[, x := axis_position(outcome, hr)]
  data[, x_low := axis_position(outcome, lower)]
  data[, x_high := axis_position(outcome, pmin(upper, exp(limits[2])))]
  data[, deaths_x := panels$deaths_x[match(outcome, panels$outcome)]]
  data[, hr_x := panels$hr_x[match(outcome, panels$outcome)]]
  data[, label := with_interval(hr, lower, upper)]
}
rows <- merge(layout[, .(analysis, y)], estimates, by = "analysis")
stopifnot(nrow(rows) == 2 * nrow(layout))
place(rows)

# Squares grow with the precision of the estimate and stay smaller than the interval
rows[, precision := sqrt((1 / se^2) / max(1 / se^2)), by = outcome]
rows[, side := pmax(0.7, pmin(1 + 0.8 * precision, x_high - x_low - 1.05))]

overall <- estimates[analysis == "Primary model" & outcome != "any_death"]
place(overall)
overall[, y := overall_y]
overall[, side := pmin(2.8, x_high - x_low - 1.05)]

figure <- ggplot() +
  add_rectangle(0, width, overall_y - 3, overall_y + 3, overall_band) +
  add_line(0, width, overall_y + 3.2, overall_y + 3.2, width = 0.45)
for (i in 1:2) {
  outcome <- panels$outcome[i]
  no_difference <- axis_position(outcome, 1)
  ticks <- axis_position(rep(outcome, 4), 1:4)
  figure <- figure +
    add_line(
      no_difference, no_difference, table_top, overall_y - 3.2,
      color = line_grey, width = 0.4, type = "22"
    ) +
    add_line(panels$left[i], panels$right[i], overall_y - 3.4, overall_y - 3.4) +
    add_line(ticks, ticks, overall_y - 3.4, overall_y - 4.3) +
    add_text(ticks, overall_y - 5.9, 1:4) +
    add_text((panels$left[i] + panels$right[i]) / 2, overall_y - 9.2, "Hazard ratio")
}

# An arrow replaces the end mark of an interval that goes beyond the axis
beyond <- rows[beyond_axis == TRUE]
figure <- figure +
  add_intervals(rows[beyond_axis == FALSE], navy, end_mark = 0.6, width = 0.45) +
  geom_segment(
    data = beyond, aes(x = x_low, xend = x_high, y = y, yend = y),
    colour = navy, linewidth = 0.45,
    arrow = arrow(length = unit(1.3, "mm"), type = "closed")
  ) +
  geom_tile(data = beyond, aes(x, y, width = side, height = side), fill = navy) +
  geom_segment(
    data = beyond, aes(x = x_low, xend = x_low, y = y - 0.6, yend = y + 0.6),
    colour = navy, linewidth = 0.45
  ) +
  add_intervals(overall, brick, end_mark = 0.95, width = 0.75)

first_panel <- rows[outcome == "cardiovascular_death"]
overall_text <- function(x, label, hjust = 1) {
  add_text(x, overall_y, label, 8.5, hjust, "bold", brick)
}
figure <- figure +
  add_text(rows$hr_x, rows$y, rows$label, hjust = 1) +
  add_text(rows$deaths_x, rows$y, with_commas(rows$deaths), hjust = 1) +
  add_text(52.5, first_panel$y, with_commas(first_panel$participants), hjust = 1) +
  add_text(2.5, layout$y, layout$label, hjust = 0) +
  add_text(0.5, heading_line$y, heading_line$heading, 8, 0, "bold") +
  overall_text(overall$hr_x, overall$label) +
  overall_text(overall$deaths_x, with_commas(overall$deaths)) +
  overall_text(52.5, with_commas(overall$participants[1])) +
  overall_text(1, "Overall, primary model", hjust = 0) +
  add_text(
    c(52.5, 64, 115, 127, 177.8), height - 10.9,
    c("n", "Deaths", "HR (95% CI)", "Deaths", "HR (95% CI)"), hjust = 1
  ) +
  add_text(c(56, 119), height - 3.5, c("A", "B"), 11, 0, "bold") +
  add_text(c(60.5, 123.5), height - 3.6, panels$title, 9, 0, "bold") +
  page(width, height)
save_figure(figure, "Figure 4", width, height)
