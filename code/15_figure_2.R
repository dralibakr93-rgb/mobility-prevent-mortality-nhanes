# Figure 2: 10-year cumulative incidence (A, B), deaths by cause (C) and differences in risk
# by underlying cause (D)
# Reads data/model_data.rds, results/incidence_curves.csv, results/standardized_risks.csv,
# results/underlying_causes.csv and results/main_models.csv
# Writes the figure as PDF, PNG and TIFF files in figures

source("code/figure_functions.R")

cohort <- readRDS("data/model_data.rds")[analyzed == TRUE]
curves <- fread("results/incidence_curves.csv")
risks <- fread("results/standardized_risks.csv")[version == "Primary" & years == 10]
risks[, `:=`(estimate = 100 * estimate, lower = 100 * lower, upper = 100 * upper)]
causes <- fread("results/underlying_causes.csv")
main_models <- fread("results/main_models.csv")
any_cause_hr <- main_models[analysis == "Primary model" & outcome == "any_death"]

group_colors <- c("No limitation" = dark_grey, "Limitation" = navy)
group_lines <- c("No limitation" = "42", "Limitation" = "solid")

# The line for limitation is drawn last, on top of the other
curves[, group := factor(group, names(group_colors))]

# Participants still followed at each labeled year, on two lines under the axis
at_risk <- rbindlist(lapply(seq(0, 10, by = 2.5), function(year) {
  cohort[, .(years = year, n = sum(followup_years >= year)), by = limitation]
}))
at_risk[, y := ifelse(limitation == 1, -6.6, -8.1)]

# One panel of curves, with the 10-year risks and their intervals to the right
# label_shift moves the two labels apart; left_margin leaves room for the row names of panel A
draw_curves <- function(outcome_name, measure_name, tag, title, label_shift, left_margin) {
  panel <- curves[outcome == outcome_name]
  ends <- risks[measure == measure_name & group %in% names(group_colors)]
  has_limitation <- ends$group == "Limitation"
  ends[, x := ifelse(has_limitation, 10.5, 10.95)]
  ends[, label_y := estimate + ifelse(has_limitation, label_shift, -label_shift)]
  ends[, label := sprintf("%s\n%.1f%% (%.1f to %.1f)", group, estimate, lower, upper)]
  row_names <- if (tag == "A") c("No. at risk", "Limitation", "No limitation") else ""

  ggplot(panel, aes(years, 100 * estimate, colour = group, linetype = group)) +
    geom_line(linewidth = 0.8) +
    geom_segment(
      data = ends, aes(x = x, xend = x, y = lower, yend = upper),
      linetype = "solid", linewidth = 0.55
    ) +
    geom_point(data = ends, aes(x, estimate), shape = 15, size = 1.35) +
    geom_segment(
      data = ends, aes(x = x - 0.13, xend = x + 0.13, y = lower, yend = lower),
      linetype = "solid", linewidth = 0.55
    ) +
    geom_segment(
      data = ends, aes(x = x - 0.13, xend = x + 0.13, y = upper, yend = upper),
      linetype = "solid", linewidth = 0.55
    ) +
    geom_text(
      data = ends, aes(x = 11.45, y = label_y, label = label),
      hjust = 0, size = points(8), family = font, lineheight = 0.98
    ) +
    scale_colour_manual(values = group_colors) +
    scale_linetype_manual(values = group_lines) +
    geom_text(
      data = at_risk, aes(years, y, label = with_commas(n)),
      inherit.aes = FALSE, size = points(8), family = font, colour = ink
    ) +
    annotate(
      "text", x = -1.35, y = c(-5.1, -6.6, -8.1), label = row_names,
      hjust = 1, size = points(8), family = font, colour = ink
    ) +
    annotate(
      "text", x = 0, y = 23.6, label = title,
      hjust = 0, size = points(9), family = font, fontface = "bold", colour = ink
    ) +
    annotate(
      "text", x = -1.9, y = 23.6, label = tag,
      hjust = 0, size = points(11), family = font, fontface = "bold", colour = ink
    ) +
    scale_x_continuous(
      breaks = seq(0, 10, by = 2.5), labels = c("0", "2.5", "5", "7.5", "10"),
      expand = c(0, 0)
    ) +
    scale_y_continuous(breaks = seq(0, 20, by = 5), expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 21.5), xlim = c(0, 11), clip = "off") +
    labs(x = "Years since examination", y = "Cumulative incidence, %") +
    theme_classic(base_size = 9, base_family = font) +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = ink),
      axis.ticks = element_line(linewidth = 0.35, colour = ink),
      axis.text = element_text(size = 8, colour = ink),
      axis.title = element_text(size = 8.5, colour = ink),
      axis.title.x = element_text(hjust = 0.45),
      legend.position = "none",
      plot.margin = margin(22, 76, 42, left_margin)
    )
}
panel_a <- draw_curves(
  "cardiovascular_death", "Cardiovascular death", "A", "Cardiovascular death",
  label_shift = 0.75, left_margin = 46
)
panel_b <- draw_curves(
  "noncardiovascular_death", "Noncardiovascular death", "B", "Noncardiovascular death",
  label_shift = 0, left_margin = 14
)

# Panel C: deaths within 10 years per 100 adults; each bar is split by cause
lower_height <- 104
row_groups <- c("Limitation", "No limitation", "Difference")
risk_of <- function(measure_name) {
  risks[measure == measure_name][match(row_groups, group), estimate]
}
bars <- data.table(
  label = row_groups,
  cardiovascular = risk_of("Cardiovascular death"),
  other = risk_of("Noncardiovascular death"),
  all = risk_of("Death from any cause"),
  y = lower_height - c(18, 25, 33)
)
shares <- risks[measure == "Noncardiovascular share of deaths"]
shares <- shares[match(c("Limitation", "No limitation", "Excess deaths"), group)]
bars[, share := sprintf("%.0f%% (%.0f to %.0f)", shares$estimate, shares$lower, shares$upper)]

bar_height <- 5.4
bar_start <- 44
mm_per_death <- 3.05
bars[, split := bar_start + mm_per_death * cardiovascular]
bars[, end := bar_start + mm_per_death * (cardiovascular + other)]
key_y <- lower_height - 12.2

lower_panels <- ggplot() +
  add_text(0.6, lower_height - 5.5, "C", 11, 0, "bold") +
  add_text(7, lower_height - 5.6, "Deaths within 10 years per 100 adults", 9, 0, "bold") +
  add_rectangle(bar_start, bar_start + 2.6, key_y - 1.3, key_y + 1.3, navy) +
  add_text(bar_start + 4, key_y, "Cardiovascular", hjust = 0) +
  add_rectangle(bar_start + 28, bar_start + 30.6, key_y - 1.3, key_y + 1.3, pale_grey) +
  add_text(bar_start + 32, key_y, "Other causes", hjust = 0) +
  add_text(137, key_y, "All causes", hjust = 1) +
  add_text(177.8, key_y, "Other causes, % (95% CI)", hjust = 1) +
  geom_rect(
    data = bars, fill = navy,
    aes(xmin = bar_start, xmax = split, ymin = y - bar_height / 2, ymax = y + bar_height / 2)
  ) +
  geom_rect(
    data = bars, fill = pale_grey,
    aes(xmin = split, xmax = end, ymin = y - bar_height / 2, ymax = y + bar_height / 2)
  ) +
  add_text(
    (bar_start + bars$split) / 2, bars$y,
    sprintf("%.1f", bars$cardiovascular), color = "white"
  ) +
  add_text((bars$split + bars$end) / 2, bars$y, sprintf("%.1f", bars$other)) +
  add_text(1, bars$y, bars$label, hjust = 0) +
  add_text(137, bars$y, sprintf("%.1f", bars$all), hjust = 1) +
  add_text(177.8, bars$y, bars$share, hjust = 1)

# Panel D: difference in the 10-year risk of each underlying cause, with any cause last
panel_top <- lower_height - 57
row_height <- 4.75
overall_y <- panel_top - nrow(causes) * row_height - 1.2 - 2.8
axis_left <- 93
axis_right <- 126
axis_limits <- c(-1, 13.6)
axis_position <- function(value) {
  axis_left + (value - axis_limits[1]) / diff(axis_limits) * (axis_right - axis_left)
}

rows <- causes[, .(
  y = panel_top - (.I - 0.5) * row_height,
  x = axis_position(100 * difference),
  x_low = axis_position(100 * difference_lower),
  x_high = axis_position(100 * difference_upper)
)]
# The square stays smaller than the interval, so both ends of the line remain visible
rows[, side := pmax(0.7, pmin(1.7, x_high - x_low - 1.05))]

any_cause <- risks[measure == "Death from any cause" & group == "Difference"]
overall <- any_cause[, .(
  y = overall_y,
  x = axis_position(estimate),
  x_low = axis_position(lower),
  x_high = axis_position(upper)
)]
overall[, side := pmin(2.7, x_high - x_low - 1.05)]

difference_text <- causes[, with_interval(
  100 * difference, 100 * difference_lower, 100 * difference_upper, digits = 1
)]
difference_text <- sub("^-0.0 ", "0.0 ", difference_text)
difference_text <- gsub("-", minus_sign, difference_text)
overall_text <- function(x, label, size = 8.5, hjust = 1) {
  add_text(x, overall_y, label, size, hjust, "bold", brick)
}
ticks <- axis_position(c(0, 5, 10))

lower_panels <- lower_panels +
  add_text(0.6, panel_top + 13.1, "D", 11, 0, "bold") +
  add_text(7, panel_top + 13, "Difference in 10-year risk by underlying cause", 9, 0, "bold") +
  add_text(76.5, panel_top + 7.6, "Deaths") +
  add_text(c(72, 90), panel_top + 3.2, c("Limitation", "No limitation"), hjust = 1) +
  add_text(151, panel_top + 7.6, "Percentage points", hjust = 1) +
  add_text(151, panel_top + 3.2, "(95% CI)", hjust = 1) +
  add_text(177.8, panel_top + 7.6, "Hazard ratio", hjust = 1) +
  add_text(177.8, panel_top + 3.2, "(95% CI)", hjust = 1) +
  add_rectangle(0, 178, overall_y - 2.7, overall_y + 2.7, overall_band) +
  add_line(0, 178, overall_y + 2.9, overall_y + 2.9, width = 0.45) +
  add_line(
    axis_position(0), axis_position(0), panel_top, overall_y - 2.9,
    color = line_grey, width = 0.4, type = "22"
  ) +
  add_intervals(rows, navy, end_mark = 0.62, width = 0.45) +
  add_intervals(overall, brick, end_mark = 0.95, width = 0.75) +
  add_text(1, rows$y, causes$cause, hjust = 0) +
  add_text(72, rows$y, causes$deaths_with_limitation, hjust = 1) +
  add_text(90, rows$y, causes$deaths_without_limitation, hjust = 1) +
  add_text(151, rows$y, difference_text, hjust = 1) +
  add_text(177.8, rows$y, causes[, with_interval(hr, lower, upper)], hjust = 1) +
  overall_text(1, "Any cause", hjust = 0) +
  overall_text(72, with_commas(sum(causes$deaths_with_limitation))) +
  overall_text(90, with_commas(sum(causes$deaths_without_limitation))) +
  overall_text(151, any_cause[, with_interval(estimate, lower, upper, digits = 1)]) +
  overall_text(177.8, any_cause_hr[, with_interval(hr, lower, upper)]) +
  add_line(axis_left, axis_right, overall_y - 3.1, overall_y - 3.1) +
  add_line(ticks, ticks, overall_y - 3.1, overall_y - 4) +
  add_text(ticks, overall_y - 5.6, c("0", "5", "10")) +
  page(178, lower_height)

# Curves above, panels C and D below
upper_height <- 92
no_margin <- theme(plot.margin = margin(0, 0, 0, 0))
figure <- wrap_elements(full = panel_a | panel_b) /
  wrap_elements(full = lower_panels + no_margin) +
  plot_layout(heights = c(upper_height, lower_height))
save_figure(figure & no_margin, "Figure 2", 178, upper_height + lower_height)
