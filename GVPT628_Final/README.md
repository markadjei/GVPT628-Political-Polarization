# Ideological sorting in the United States (ANES 1972–2024)
GVPT 628 final project — working analysis and presentation draft.

## Reproduce
1. Download ANES Time Series Cumulative Data File (Feb 5, 2026), Stata version, from https://electionstudies.org/.
2. Extract `anes_timeseries_cdf_stata_20260205.dta` and rename it `data/anes.dta`.
3. From the project root, install R packages `haven`, `dplyr`, `tidyr`, `ggplot2`, `readr` and run `source('scripts/analysis.R')`.
4. Results appear in `data/weighted_trends.csv` and `figures/`.

## Definitions
Democrats include party ID 1–3; Republicans include 5–7 (leaners included). Ideology: 1–3 liberal, 4 moderate, 5–7 conservative. Codes 0, 9 and missing are excluded. Weighted percentages use VCF0009z. Analysis starts in 1972 because of the ideology measure's coverage.

## Cautions
Descriptive associations, not causal effects. Survey question wording, interview mode, weights and sample composition may differ across waves. Current graphs do not display sampling uncertainty. Review the ANES weight appendix and item nonresponse before submission. Raw ANES dataset is intentionally excluded from the public-facing ZIP; consult ANES sharing terms.

## Source
American National Election Studies (2026). *ANES Time Series Cumulative Data File, February 5, 2026 version.* https://electionstudies.org/
