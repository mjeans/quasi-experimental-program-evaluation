# Create design diagnostics after the estimators have been run.

suppressPackageStartupMessages({
  library(cobalt)
  library(dplyr)
  library(ggplot2)
  library(MatchIt)
  library(readr)
  library(tibble)
})

input_path <- "data/synthetic_program_data.csv"
source("R/portfolio_report.R")
if (!file.exists(input_path)) {
  stop("Run R/01_generate_synthetic_data.R before creating diagnostics.")
}

dir.create("outputs", showWarnings = FALSE, recursive = TRUE)
evaluation_data <- read_csv(input_path, show_col_types = FALSE)

source("R/design_diagnostics.R")
primary <- assess_design(evaluation_data, "Primary")
evaluation_data$propensity_score <- primary$raw

overlap_plot <- ggplot(
  evaluation_data,
  aes(
    x = propensity_score,
    fill = factor(program),
    color = factor(program)
  )
) +
  geom_density(alpha = 0.22, linewidth = 0.8) +
  scale_fill_manual(
    values = c("#64748B", "#15803D"),
    labels = c("Comparison", "Program")
  ) +
  scale_color_manual(
    values = c("#475569", "#166534"),
    labels = c("Comparison", "Program")
  ) +
  labs(
    title = "Propensity-score overlap before matching",
    x = "Estimated propensity score",
    y = "Density",
    fill = NULL,
    color = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")

ggsave(
  "outputs/propensity_overlap.png",
  overlap_plot,
  width = 8,
  height = 5,
  dpi = 160
)

matched_design <- primary$match

png("outputs/love_plot.png", width = 1400, height = 900, res = 160)
love.plot(
  matched_design,
  stats = "mean.diffs",
  binary = "std",
  abs = TRUE,
  thresholds = c(m = 0.10),
  var.order = "unadjusted",
  colors = c("#64748B", "#15803D"),
  shapes = c(16, 17),
  sample.names = c("Before matching", "After matching")
)
dev.off()

balance_plot <- love.plot(matched_design, stats = "mean.diffs", binary = "std",
  abs = TRUE, thresholds = c(m = .10), var.order = "unadjusted",
  colors = c("#687b89", "#087e83"), shapes = c(16, 17),
  sample.names = c("Before matching", "After matching")) +
  labs(title = "Covariate balance before and after matching",
       subtitle = "Synthetic multisite evaluation; all differences standardized")
publish_plot(overlap_plot, "assets/propensity-overlap.svg", "Propensity-score overlap",
             "Synthetic propensity-score distributions before matching; overlap is necessary but not sufficient for causal identification.")
publish_plot(balance_plot, "assets/covariate-balance.svg", "Covariate balance",
             "Absolute standardized differences before and after matching; reference line at 0.10.")
effects <- read_csv("outputs/effect_estimates.csv", show_col_types = FALSE)
effects$estimator <- factor(effects$estimator, levels = rev(effects$estimator))
effect_plot <- ggplot(effects, aes(estimate, estimator)) +
  geom_vline(xintercept = 0, color = "#687b89", linetype = 2) +
  geom_segment(aes(x = conf_low, xend = conf_high, yend = estimator), color = "#087e83", linewidth = 1) +
  geom_point(color = "#087e83", size = 3) +
  labs(title = "Effect estimates depend on the design",
       subtitle = "Synthetic data; site-clustered HC1 variance and t intervals (G - 1 df)",
       x = "Outcome-point difference (95% CI)", y = NULL,
       caption = "Matched-treated subset and full treated population are not interchangeable targets.")
publish_plot(effect_plot, "assets/effect-estimates.svg", "Evaluation estimates with uncertainty",
             "Four descriptive or adjusted estimates; intervals use site-clustered standard errors and a t reference.")
flow <- read_csv("outputs/matching_flow.csv", show_col_types = FALSE)
weights <- read_csv("outputs/weight_diagnostics.csv", show_col_types = FALSE)
balance <- read_csv("outputs/balance_table.csv", show_col_types = FALSE)
stress_balance <- read_csv("outputs/low_overlap_balance.csv", show_col_types = FALSE)
stress_treated <- filter(weights, scenario == "Low overlap", group == "Program")
stress_controls <- filter(weights, scenario == "Low overlap", group == "Comparison")
worst <- stress_balance[which.max(abs(stress_balance$smd_weighted)), ]
write_research_report(c("# Executed program-evaluation report", "",
  "## Question and design", "",
  "Can a prespecified matching/weighting workflow recover the constant 2.75-point effect in a synthetic multisite evaluation? Treatment depends on observed baseline factors. Real-world identification additionally requires no unmeasured confounding, positivity, and consistency.", "",
  "## Who remains matched?", "", md_table(flow), "",
  "The standardized propensity-score caliper is 0.10. It was tightened after an outcome-blind balance audit; see [design revision](../docs/design-revision.md). The original 0.20 rule failed the declared 0.10 balance threshold.", "",
  "A caliper can exclude treated observations. The matched analysis targets the retained treated subset when this occurs; weighting targets the full treated population under its assumptions.", "",
  "## Design diagnostics", "", "![Covariate balance](../assets/covariate-balance.svg)", "",
  "![Propensity overlap](../assets/propensity-overlap.svg)", "",
  "## Balance after weighting", "",
  "Signed standardized differences compare program minus comparison. All three columns use the original treated distribution for standardization. The distance row describes the fitted score, not an additional covariate.", "",
  md_table(select(balance, -variable_type)), "",
  "## What if overlap deteriorates?", "",
  "For the stress test, multiply the centered fitted log odds of participation by four, redraw participation on the same baseline records and refit the design. No outcomes are used or effects estimated for this reassignment.", "",
  md_table(select(weights, scenario, group, n, matched, outside_support, clipped_low, clipped_high, effective_n, maximum_weight)), "",
  "Outside support means outside the intersection of the two groups' raw fitted-score ranges. The clipping counts are scores below 0.01 or above 0.99. The treated keep weight 1; comparison weights are the odds of the clipped score. Effective n is the squared sum of weights divided by the sum of squared weights.", "",
  sprintf("Under low overlap, matching retains %d of %d treated people. Their mean baseline score is %.1f versus %.1f among all treated people. The matched result would concern this subset, not everyone who participated.", stress_treated$matched, stress_treated$n, stress_treated$matched_baseline_mean, stress_treated$baseline_mean), "",
  sprintf("Weighting keeps all records but the comparison group's effective sample size is only %.1f. The largest absolute weighted difference is %.3f (%s), above the 0.10 diagnostic threshold. Clipping alone does not support a full-treated effect here.", stress_controls$effective_n, abs(worst$smd_weighted), worst$covariate), "",
  "[Support, clipping and baseline means](weight_diagnostics.csv) · [Stress-test balance](low_overlap_balance.csv)", "",
  "## Estimates", "", "![Effect estimates](../assets/effect-estimates.svg)", "", md_table(effects), "",
  "## Limitations", "", "These are synthetic recovery checks, not evidence of a real program effect. Site-clustered HC1 intervals do not capture every source of matching/propensity-estimation uncertainty. Caliper restrictions change the analyzed population. No unmeasured-confounding sensitivity model is claimed."))
