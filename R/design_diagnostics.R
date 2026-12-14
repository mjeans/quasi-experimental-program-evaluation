# Design uses treatment and baseline variables only, never an outcome.
propensity_formula <- program ~
  baseline_score + age + female + urban + prior_service + factor(region)

assess_design <- function(data, scenario) {
  design <- data[, all.vars(propensity_formula)]
  matched <- matchit(
    formula = propensity_formula, data = design, method = "nearest",
    distance = "glm", estimand = "ATT", ratio = 1, replace = FALSE,
    # Locked after an outcome-blind audit; see docs/design-revision.md.
    caliper = 0.10, std.caliper = TRUE
  )
  raw <- unname(matched$distance)
  stopifnot(length(raw) == nrow(design), all(is.finite(raw)))
  clipped <- pmin(pmax(raw, 0.01), 0.99)
  treated <- design$program == 1
  att <- ifelse(treated, 1, clipped / (1 - clipped))
  retained <- matched$weights > 0

  # Use the same unadjusted treated-group denominator for both designs.
  balance <- bal.tab(
    propensity_formula, data = design, distance = raw, un = TRUE,
    weights = data.frame(matched = matched$weights, weighted = att),
    binary = "std", estimand = "ATT", s.d.denom = "treated"
  )$Balance |>
    as.data.frame() |>
    rownames_to_column("covariate") |>
    transmute(covariate, variable_type = Type, smd_unadjusted = Diff.Un,
              smd_matched = Diff.matched, smd_weighted = Diff.weighted)

  # Use the intersection of both groups' observed score ranges, not
  # their clipped endpoints. This is only a coarse check of overlap.
  lower <- max(min(raw[treated]), min(raw[!treated]))
  upper <- min(max(raw[treated]), max(raw[!treated]))
  diagnostics <- bind_rows(lapply(1:0, function(g) {
    rows <- design$program == g
    w <- att[rows]
    score <- raw[rows]
    tibble(
      scenario = scenario, group = c("Comparison", "Program")[g + 1],
      n = sum(rows), matched = sum(rows & retained),
      support_low = lower, support_high = upper,
      outside_support = sum(score < lower | score > upper),
      clipped_low = sum(score < 0.01), clipped_high = sum(score > 0.99),
      effective_n = sum(w)^2 / sum(w^2), maximum_weight = max(w),
      baseline_mean = mean(design$baseline_score[rows]),
      matched_baseline_mean = mean(design$baseline_score[rows & retained])
    )
  }))
  list(match = matched, raw = raw, weights = att, balance = balance,
       diagnostics = diagnostics)
}
