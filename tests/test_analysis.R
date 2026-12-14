effects <- read.csv("outputs/effect_estimates.csv")
balance <- read.csv("outputs/balance_table.csv")
flow <- read.csv("outputs/matching_flow.csv")
weights <- read.csv("outputs/weight_diagnostics.csv")
stress <- read.csv("outputs/low_overlap_balance.csv")
treated <- subset(weights, group == "Program")
controls <- subset(weights, group == "Comparison")
stopifnot(
  nrow(weights) == 4L, nrow(balance) == 9L,
  identical(balance$covariate, stress$covariate),
  identical(treated$scenario, c("Primary", "Low overlap")),
  identical(controls$scenario, treated$scenario),
  all(treated$n == c(1301, 1194)), all(treated$matched == c(918, 448)),
  all(treated$matched == controls$matched),
  all(treated$effective_n == treated$n), all(treated$maximum_weight == 1),
  all(weights$support_low < weights$support_high),
  all(weights$outside_support == c(5, 8, 49, 82)),
  all(weights$clipped_low == c(0, 0, 1, 90)),
  all(weights$clipped_high == c(0, 0, 96, 1)),
  all(abs(controls$effective_n - c(755.021, 55.669)) < 0.01),
  abs(controls$maximum_weight[2] - 99) < 1e-8,
  max(abs(balance$smd_weighted)) < .10,
  max(abs(stress$smd_weighted)) > .20,
  max(abs(stress$smd_matched)) < .10
)

# Recompute a weighted standardized difference without MatchIt or cobalt.
raw <- read.csv("data/synthetic_program_data.csv")
propensity <- glm(program ~ baseline_score + age + female + urban +
                    prior_service + factor(region), data = raw, family = binomial())
odds <- exp(predict(propensity))
control <- raw$program == 0
target <- raw$baseline_score[!control]
weighted_mean <- weighted.mean(raw$baseline_score[control], odds[control])
reference <- (mean(target) - weighted_mean) / sd(target)
stopifnot(abs(reference - balance$smd_weighted[balance$covariate == "baseline_score"]) < 1e-8)
stopifnot(nrow(effects) == 4L, all(is.finite(effects$estimate)),
          all(effects$conf_low < effects$estimate), all(effects$conf_high > effects$estimate),
          all(effects$clusters == 60), all(effects$degrees_freedom == 59),
          max(abs(balance$smd_matched)) < .10,
          all(flow$before == flow$matched + flow$unmatched))
# A prespecified tolerance for this fixed synthetic data-generating process.
stopifnot(all(abs(effects$estimate[effects$estimator != "Unadjusted difference"] - 2.75) < 1.0))
cat("Balance, matching flow, clustered intervals, and synthetic recovery checks passed.\n")
