
# The Evolution of Political Polarization in the United States, 1972–2024

### Ideological Sorting, Partisan Asymmetry, and Policy Divergence

**Author:** Mark Adjei  
**Course:** GVPT 628  
**Institution:** University of Maryland, College Park  
**Date:** December 2026

## Project overview

This project examines the evolution of political polarization in the United States using the American National Election Studies (ANES) Cumulative Time Series Data File.

The analysis goes beyond conventional measures of ideological sorting by examining partisan asymmetry, ideological distance, nonlinear historical trends, and disagreement over selected policy issues.

## Research question

How has ideological polarization between Democrats and Republicans evolved from 1972 to 2024, to what extent has this process been asymmetric, and how has ideological separation been accompanied by partisan policy divergence?

## Main findings

- Liberal identification among Democrats increased from 36.1% in 1972 to 61.7% in 2024.
- Conservative identification among Republicans increased from 53.4% to 77.4%.
- Republicans exhibited higher ideological alignment, but the difference in estimated linear sorting rates was not statistically significant (p = 0.270).
- Ideological distance between the parties increased from 0.87 to 2.38 points on the seven-point ideological scale.
- Nonlinear models suggest that ideological divergence accelerated over time.
- The partisan government services gap increased from 29.1 to 51.2 percentage points.
- The partisan abortion gap increased from 3.5 to 52.3 percentage points.
- The ideological distance trend remains positive across alternative weighting and sample specifications.

## Research overview

![Overview of the main research findings](figures/figure_7_research_overview.png)

## Analytical methods

The project incorporates:

1. Weighted descriptive statistics.
2. Ideological sorting and endpoint comparisons.
3. Wave-level OLS regression with HC3 robust standard errors.
4. Paired-wave partisan asymmetry analysis.
5. Ideological distance measurement.
6. Linear, quadratic, and piecewise regression models.
7. Model comparison using R-squared, adjusted R-squared, AIC, and BIC.
8. Policy divergence analysis.
9. Raw and detrended correlations.
10. Robustness and breakpoint sensitivity analyses.

## Repository structure

| File or directory | Description |
|---|---|
| `analysis.qmd` | Quarto research report source |
| `analysis.html` | Standalone rendered research report |
| `_quarto.yml` | Quarto project configuration |
| `scripts/GVPT628_Analysis.R` | Original baseline analysis |
| `scripts/GVPT628_Extended_Analysis.R` | Complete extended analysis |
| `tables/` | 19 statistical results tables |
| `figures/` | 11 figures, including seven extended visualizations |
| `memo/` | Final research memo |
| `data/` | Data acquisition instructions |

## Start here

For readers primarily interested in the findings, begin with the final research memo in the `memo/` directory.

The `analysis.html` file provides a detailed presentation of the methodology, statistical results, visualizations, and limitations. Download and open it in a web browser.

The `analysis.qmd` file contains the reproducible Quarto source.

## Data source

American National Election Studies (ANES), Time Series Cumulative Data File, February 5, 2026 release.

Official website:

https://electionstudies.org/

The original dataset is not included in this repository because of its size. Users should obtain it directly from ANES and comply with the applicable data-use terms.

## Reproducing the analysis

### Step 1: Install the required software

- R
- RStudio (recommended)
- Quarto

### Step 2: Install the required R packages

```r
install.packages(c(
  "haven",
  "tidyselect",
  "ggplot2",
  "scales",
  "patchwork",
  "knitr"
))
```

### Step 3: Prepare the dataset

Download the February 5, 2026 Stata release of the ANES Cumulative Time Series Data File.

Place the extracted dataset in the `data/` directory:

```
data/anes_timeseries_cdf_stata_20260205.dta
```

### Step 4: Run the complete analysis

From the project root, execute:

```r
source("scripts/GVPT628_Extended_Analysis.R")
```

The script generates baseline and extended statistical results and figures.

### Step 5: Update the report inputs

```r
dir.create("tables", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

file.copy(
  list.files(
    "GVPT628_R_results",
    pattern = "\\.csv$",
    full.names = TRUE
  ),
  "tables",
  overwrite = TRUE
)

file.copy(
  list.files(
    "GVPT628_R_results",
    pattern = "\\.png$",
    full.names = TRUE
  ),
  "figures",
  overwrite = TRUE
)

file.copy(
  list.files(
    "GVPT628_Extended_results",
    full.names = TRUE
  ),
  "tables",
  overwrite = TRUE
)

file.copy(
  list.files(
    "GVPT628_Extended_figures",
    full.names = TRUE
  ),
  "figures",
  overwrite = TRUE
)
```

### Step 6: Render the Quarto report

Run the following in a terminal:

```bash
quarto render analysis.qmd --to html
```

Alternatively, open `analysis.qmd` in RStudio and select Render.

The HTML report can also be rendered directly from the supplied statistical tables and figures without downloading the original ANES dataset.

## Verification status

The baseline and extended R analyses were successfully executed in RStudio. The original statistical results were checked against the earlier reference outputs.

The extended statistical tables and visualizations were generated through the R analysis, and the updated Quarto report was successfully rendered on December 15, 2026.

## Limitations

- The ANES data consist of repeated cross-sectional surveys rather than a panel of the same individuals.
- Ideological self-placement is treated as approximately interval-scaled when calculating ideological distance.
- Survey weighting, nonresponse, and survey modes vary across study years.
- HC3 standard errors do not fully account for the ANES complex sampling design or serial correlation.
- Endpoint significance tests use exploratory effective-sample-size approximations.
- Historical breakpoints are exploratory rather than causal.
- Presidential administration comparisons are descriptive.
- The two selected policy issues do not capture every dimension of political polarization.
- The analysis does not directly measure affective polarization.

## Academic purpose

This repository was developed as a final research project for GVPT 628 at the University of Maryland, College Park.
