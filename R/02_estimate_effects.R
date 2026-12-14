# Estimate the ATT with matching and two prespecified robustness models.

suppressPackageStartupMessages({
  library(cobalt)
  library(dplyr)
  library(lmtest)
  library(MatchIt)
  library(readr)
  library(sandwich)
  library(tibble)
})

input_path <- "data/synthetic_program_data.csv"
if (!file.exists(input_path)) {
  stop("Run R/01_generate_synthetic_data.R before estimating effects.")
}

dir.create("outputs", showWarnings = FALSE, recursive = TRUE)
evaluation_data <- read_csv(input_path, show_col_types = FALSE)

source("R/design_diagnostics.R")
primary <- assess_design(evaluation_data, "Primary")
matched_data <- match_data(primary$match, data = evaluation_data)
balance_table <- primary$balance
stopifnot(max(abs(balance_table$smd_matched)) < 0.10,
          max(abs(balance_table$smd_weighted)) < 0.10)
write_csv(balance_table, "outputs/balance_table.csv")

# A design-only stress test: amplify the centered fitted log odds fourfold
# and redraw participation. The old outcome is invalid under reassignment.
set.seed(20261214)
stress_data <- evaluation_data[, all.vars(propensity_formula)]
log_odds <- qlogis(primary$raw)
stress_data$program <- rbinom(nrow(stress_data), 1,
                             plogis(4 * (log_odds - mean(log_odds))))
stress <- assess_design(stress_data, "Low overlap")
write_csv(stress$balance, "outputs/low_overlap_balance.csv")
write_csv(bind_rows(primary$diagnostics, stress$diagnostics),
          "outputs/weight_diagnostics.csv")

matching_flow <- bind_rows(lapply(0:1, function(group) {
  before <- sum(evaluation_data$program == group)
  after <- sum(matched_data$program == group)
  tibble(group = c("Comparison", "Program")[group + 1],
         before = before, matched = after, unmatched = before - after,
         retained_percent = 100 * after / before)
}))
write_csv(matching_flow, "outputs/matching_flow.csv")
matched_label <- if (any(matching_flow$unmatched[matching_flow$group == "Program"] > 0)) {
  "Matched-treated subset"
} else "Matched ATT"

clustered_program_effect <- function(model, data, label) {
  variance <- vcovCL(model, cluster = data$site_id, type = "HC1")
  estimate <- unname(coef(model)["program"])
  std_error <- unname(sqrt(diag(variance))["program"])
  clusters <- length(unique(data$site_id))
  critical <- qt(.975, df = clusters - 1)

  tibble(
    estimator = label,
    estimate = estimate,
    std_error = std_error,
    conf_low = estimate - critical * std_error,
    conf_high = estimate + critical * std_error,
    n = nobs(model),
    clusters = clusters,
    degrees_freedom = clusters - 1
  )
}

unadjusted_model <- lm(outcome ~ program, data = evaluation_data)
adjusted_model <- lm(
  outcome ~ program + baseline_score + age + female + urban +
    prior_service + factor(region),
  data = evaluation_data
)
matched_model <- lm(
  outcome ~ program + baseline_score + age + female + urban +
    prior_service + factor(region),
  data = matched_data,
  weights = weights
)

evaluation_data$att_weight <- primary$weights
weighted_model <- lm(
  outcome ~ program + baseline_score + age + female + urban +
    prior_service + factor(region),
  data = evaluation_data,
  weights = att_weight
)

effect_estimates <- bind_rows(
  clustered_program_effect(
    unadjusted_model,
    evaluation_data,
    "Unadjusted difference"
  ),
  clustered_program_effect(
    adjusted_model,
    evaluation_data,
    "Regression adjusted"
  ),
  clustered_program_effect(
    matched_model,
    matched_data,
    matched_label
  ),
  clustered_program_effect(
    weighted_model,
    evaluation_data,
    "ATT weighted"
  )
) |>
  mutate(
    across(
      c(estimate, std_error, conf_low, conf_high),
      ~ round(.x, 3)
    )
  )

write_csv(effect_estimates, "outputs/effect_estimates.csv")

print(effect_estimates)
