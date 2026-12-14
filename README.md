# Quasi-experimental program evaluation

A reproducible evaluation of a hypothetical service program using synthetic administrative data. The project estimates the average treatment effect on participants while making the design assumptions, balance diagnostics, and sensitivity of the estimate visible.

This is a portfolio demonstration. The data are generated in the repository and do not represent a real organization, client, or participant.

![Quasi-experimental evaluation design](assets/evaluation-design.svg)

## Evaluation question

Among eligible participants, what was the effect of program participation on the follow-up outcome after accounting for observed baseline differences between participants and nonparticipants?

## Design

1. Generate a synthetic multisite administrative dataset with realistic selection into the program.
2. Estimate propensity scores from prespecified baseline covariates.
3. Perform 1:1 nearest-neighbor matching with a caliper.
4. Check standardized differences after matching and ATT weighting. Stress-test limited overlap without looking at outcomes.
5. Estimate the participant effect with site-clustered standard errors.
6. Compare the matched estimate with adjusted-regression and ATT-weighted estimates.

The weighting target is the average treatment effect on the treated (ATT). Matching targets the **retained treated subset** when the caliper excludes participants. The workflow treats the propensity model as a design tool: outcome results are not interpreted until common support and balance have been reviewed. See the [outcome-blind design revision](docs/design-revision.md).

## Repository structure

~~~text
R/
  01_generate_synthetic_data.R
  02_estimate_effects.R
  03_diagnostics.R
  design_diagnostics.R
analysis/
  program_evaluation.qmd
stata/
  quasi_experimental_analysis.do
data/
  README.md
.github/workflows/
  validate-analysis.yml
~~~

## Run the analysis

With R 4.6.x (reference: 4.6.1):

~~~r
source("scripts/restore_environment.R")

source("R/01_generate_synthetic_data.R")
source("R/02_estimate_effects.R")
source("R/03_diagnostics.R")
source("tests/test_analysis.R")
~~~

With Quarto, `knitr` and `rmarkdown` installed, run `quarto render analysis/program_evaluation.qmd` from the repository root. CI checks this render as well as the R tests.

The companion Stata workflow reads the same generated CSV but uses different matching, caliper, variance, and doubly robust estimation conventions. It is a teaching companion, **not a numerical replication** of the R results. Only R is executed in CI; Stata requires a commercial license.

## Outputs

Read the [executed evaluation report](outputs/report.md) for matching flow, overlap, balance, estimates, and limitations.

**Why the target matters:** Under [simulated low overlap](outputs/report.md#what-if-overlap-deteriorates), only 448 of 1,194 treated people remain matched. Weighting keeps all records, but 1,206 comparison records yield an effective sample size of just 55.7. The stress test therefore reports design diagnostics, not a program effect.

![Covariate balance before and after matching, synthetic data](assets/covariate-balance.svg)

![Evaluation estimates and site-clustered 95% intervals, synthetic data](assets/effect-estimates.svg)

Running the project creates:

- `outputs/effect_estimates.csv` with unadjusted, regression-adjusted, matched, and ATT-weighted estimates
- [Primary balance](outputs/balance_table.csv) and [low-overlap balance](outputs/low_overlap_balance.csv) with unadjusted, matched and ATT-weighted standardized differences
- [Weight diagnostics](outputs/weight_diagnostics.csv) with raw support, clipping counts, effective sample sizes and the composition of matched groups
- `outputs/love_plot.png` for covariate balance
- `outputs/propensity_overlap.png` for common-support assessment

## Interpretation boundaries

Matching can improve comparability on observed baseline variables, but it cannot remove bias from unmeasured confounding. A real evaluation would also document intervention timing, attrition, data provenance, spillovers, missing-data mechanisms, and the plausibility of conditional exchangeability with subject-matter experts.

## Skills demonstrated

Program evaluation · causal inference · propensity-score matching · balance diagnostics · clustered inference · reproducible analysis · R · Stata

## License

MIT

## Reproducible environment

Restore dependencies with `Rscript scripts/restore_environment.R` before running the analysis from the repository root. See [environment notes](docs/environment.md) and the committed `renv.lock`.
