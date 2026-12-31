# Packages, settings and functions shared by the analysis scripts

suppressPackageStartupMessages({
  library(data.table)
  library(survey)
  library(survival)
  library(splines)
})

# How the survey package treats a stratum with one sampling unit
options(survey.lonely.psu = "adjust")

# Processor cores used for the jackknife; Windows can use only one here
cores <- if (.Platform$OS.type == "windows") 1 else parallel::detectCores()

# Covariates of the primary model: PREVENT risk and age as natural splines, and sex
risk_terms <- "risk_spline1 + risk_spline2 + risk_spline3"
age_terms <- "age_spline1 + age_spline2 + age_spline3"
primary_covariates <- paste(risk_terms, age_terms, "female", sep = " + ")

# Covariates that Model 2 adds to the primary model
added_covariates <- "race_ethnicity + education + income_ratio + smoking + lung_disease + cancer"

# Outcomes compared in every analysis
main_outcomes <- c("cardiovascular_death", "noncardiovascular_death")

# Survey design built on all examined participants, so that subgroups keep the full design
survey_design <- function(data, weights = ~exam_weight) {
  svydesign(
    ids = ~psu,
    strata = ~interaction(cycle, stratum, drop = TRUE),
    weights = weights,
    data = as.data.frame(data),
    nest = TRUE
  )
}

# Survey-weighted cause-specific Cox model
fit_cox <- function(outcome, exposure, covariates, design,
                    time = "followup_years", start = NULL) {
  times <- paste(c(start, time), collapse = ", ")
  formula <- paste0("Surv(", times, ", ", outcome, ") ~ ", exposure, " + ", covariates)
  svycoxph(as.formula(formula), design = design)
}

# Hazard ratio of one model term, with a t interval on the design degrees of freedom
hazard_ratio <- function(model, term, analysis, outcome, design) {
  estimate <- coef(model)[[term]]
  se <- sqrt(diag(vcov(model)))[[term]]
  df <- degf(design)
  critical <- qt(0.975, df)
  data.table(
    analysis = analysis,
    outcome = outcome,
    term = term,
    participants = model$n,
    deaths = model$nevent,
    hr = exp(estimate),
    lower = exp(estimate - critical * se),
    upper = exp(estimate + critical * se),
    p_value = 2 * pt(-abs(estimate / se), df),
    log_hr = estimate,
    se = se
  )
}

# Hazard ratios for any mobility limitation compared with none, one row for each outcome
compare_limitation <- function(analysis, design, covariates = primary_covariates,
                               outcomes = main_outcomes, ...) {
  rows <- lapply(outcomes, function(outcome) {
    model <- fit_cox(outcome, "limitation", covariates, design, ...)
    hazard_ratio(model, "limitation", analysis, outcome, design)
  })
  rbindlist(rows)
}

# Interaction between limitation and another variable, one row for each outcome
# main_effect is FALSE when the covariates already hold the variable in another form
test_interaction <- function(analysis, variable, design, main_effect = TRUE) {
  term <- paste0("limitation:", variable)
  exposure <- paste0("limitation + ", term)
  if (main_effect) exposure <- paste0(exposure, " + ", variable)
  rows <- lapply(main_outcomes, function(outcome) {
    model <- fit_cox(outcome, exposure, primary_covariates, design)
    hazard_ratio(model, term, analysis, outcome, design)
  })
  rbindlist(rows)
}

# Follow-up ended at a given number of years; later deaths no longer count as events
end_followup_at <- function(data, years) {
  data <- copy(data)
  late <- data$followup_years > years
  for (outcome in c(main_outcomes, "any_death")) {
    set(data, which(late), outcome, 0L)
  }
  data[, followup_years := pmin(followup_years, years)]
  data[]
}

# Natural cubic spline with 3 degrees of freedom; missing values stay missing
spline_basis <- function(x, knots, boundaries) {
  basis <- matrix(NA_real_, length(x), 3)
  known <- which(is.finite(x))
  basis[known, ] <- ns(x[known], knots = knots, Boundary.knots = boundaries)
  basis
}

# Jackknife replicate weights of the analyzed participants
jackknife_weights <- function(data) {
  design <- as.svrepdesign(survey_design(data), type = "JKn", compress = FALSE)
  list(
    weights = weights(design, "analysis")[data$analyzed, ],
    scale = design$scale * design$rscales
  )
}

# A statistic calculated once with every set of replicate weights, one column for each set
replicate_statistic <- function(statistic, replicate_weights) {
  columns <- parallel::mclapply(
    seq_len(ncol(replicate_weights)),
    function(j) statistic(replicate_weights[, j]),
    mc.cores = cores
  )
  do.call(cbind, columns)
}

jackknife_se <- function(estimate, replicates, scale) {
  squared <- (replicates - estimate)^2
  sqrt(rowSums(sweep(squared, 2, scale, "*")))
}

# Interval on the logit scale, so that a risk or a share stays between 0 and 1
logit_interval <- function(estimate, se, critical) {
  logit_se <- se / (estimate * (1 - estimate))
  list(
    lower = plogis(qlogis(estimate) - critical * logit_se),
    upper = plogis(qlogis(estimate) + critical * logit_se)
  )
}

# Times at which anyone in the cohort died within 10 years
death_times <- function(people) {
  sort(unique(people[any_death == 1 & followup_years <= 10, followup_years]))
}

# Breslow hazard at each death time: weighted deaths divided by the weighted risk still followed
breslow_hazard <- function(event, followup, relative_hazard, weights, times) {
  longest_first <- order(followup, decreasing = TRUE)
  risk_sum <- cumsum((weights * relative_hazard)[longest_first])
  at_risk <- risk_sum[findInterval(-times, -followup[longest_first])]
  position <- match(followup, times, nomatch = 0)
  sums <- rowsum((weights * event)[position > 0], position[position > 0])
  deaths <- numeric(length(times))
  deaths[as.integer(rownames(sums))] <- sums[, 1]
  hazard <- deaths / at_risk
  hazard[!is.finite(hazard)] <- 0
  hazard
}

# Cox model of one cause of death: coefficients and baseline hazard
fit_cause <- function(event, predictors, people, weights, times) {
  used <- weights > 0
  model <- coxph(
    Surv(people$followup_years[used], event[used]) ~ predictors[used, ],
    weights = weights[used]
  )
  coefficients <- coef(model)
  relative_hazard <- exp(drop(predictors %*% coefficients))
  list(
    coefficients = coefficients,
    baseline = breslow_hazard(event, people$followup_years, relative_hazard, weights, times)
  )
}

# Average cumulative incidence of several competing causes
# relative_hazards: one vector for each cause, one value for each person
# baselines: one vector for each cause, one value for each death time
cumulative_incidence <- function(relative_hazards, baselines, weights, curve = FALSE) {
  n_times <- length(baselines[[1]])
  total_hazard <- 0
  for (k in seq_along(baselines)) {
    hazard_before <- c(0, cumsum(baselines[[k]]))[seq_len(n_times)]
    total_hazard <- total_hazard + outer(relative_hazards[[k]], hazard_before)
  }
  weighted_survival <- weights * exp(-total_hazard)
  increments <- sapply(seq_along(baselines), function(k) {
    colSums(weighted_survival * relative_hazards[[k]]) * baselines[[k]] / sum(weights)
  })
  if (curve) apply(increments, 2, cumsum) else colSums(increments)
}

# Standardized risks when everyone is given the same exposure
# exposure: values for the first columns of the predictor matrix
standardized_risk <- function(cause_models, predictors, exposure, weights, curve = FALSE) {
  for (j in seq_along(exposure)) {
    predictors[, j] <- exposure[j]
  }
  relative_hazards <- lapply(cause_models, function(model) {
    exp(drop(predictors %*% model$coefficients))
  })
  baselines <- lapply(cause_models, function(model) model$baseline)
  cumulative_incidence(relative_hazards, baselines, weights, curve)
}

# Short version of a table of hazard ratios for the console
show_hazard_ratios <- function(results) {
  text <- results[, .(
    analysis,
    outcome = sub("_death", "", outcome),
    participants,
    deaths,
    hazard_ratio = sprintf("%.2f (%.2f to %.2f)", hr, lower, upper),
    p_value = signif(p_value, 2)
  )]
  print(text, nrows = nrow(text))
}
