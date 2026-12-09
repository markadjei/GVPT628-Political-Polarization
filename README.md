# Political Polarization in the United States, 1972–2024

**GVPT 628 — Final Research Project**  
University of Maryland, College Park  
December 2026

## Project Overview

This project examines how the relationship between party identification and political ideology has changed in the United States between 1972 and 2024.

Using data from the American National Election Studies (ANES) Cumulative Time Series, I investigate whether Democrats have become more likely to identify as liberal and Republicans more likely to identify as conservative.

I also examine changes in the proportion of moderate and cross-pressured partisans, differences in selected policy preferences, and ideological patterns across presidential administrations.

## Research Questions

The project evaluates three main hypotheses:

- **H1:** Liberal identification among Democrats and conservative identification among Republicans have increased over time.
- **H2:** Conservative Democrats and liberal Republicans have become less common.
- **H3:** The proportion of ideological moderates within both parties has declined.

Additional descriptive analyses explore government services preferences, abortion attitudes, and presidential administration periods.

## Data and Methods

The analysis uses the ANES Cumulative Time Series, 1948–2024, February 5, 2026 release.

The primary ideological analysis covers 22 available election studies from 1972 through 2024.

Key variables include:

- `VCF0004`: Survey year
- `VCF0301`: Party identification
- `VCF0803`: Liberal–conservative ideological identification
- `VCF0009z`: Survey weight
- `VCF0839`: Government services and spending preferences
- `VCF0838`: Abortion policy preferences

I calculate weighted within-party percentages and estimate linear trends across survey waves using ordinary least squares with HC3 robust standard errors.

The analysis is observational. The exploratory endpoint tests do not fully adjust for ANES complex survey designs, and presidential administration comparisons should not be interpreted causally.

## Main Findings

Between 1972 and 2024:

- Liberal identification among Democrats increased from approximately 36.1% to 61.7%.
- Conservative identification among Republicans increased from approximately 53.4% to 77.4%.
- Conservative Democrats and liberal Republicans became less common.
- The proportion of moderates declined within both parties.

The results provide evidence of increased ideological sorting. However, changes in ideological identification do not necessarily imply that all Americans have become more extreme on individual policy issues.

## Repository Structure

- `scripts/GVPT628_Analysis.R` — R analysis script
- `analysis.qmd` — Quarto report source
- `analysis.html` — Rendered research report
- `_quarto.yml` — Quarto configuration
- `tables/` — Six CSV tables containing the analysis results
- `figures/` — Four figures showing ideological and policy trends
- `GVPT628_Final_Research_Memo_Black_Headings.docx` — Final research memo
- `data/` — Dataset documentation and location for the ANES data

## Reproducing the Analysis

1. Download the ANES Cumulative Time Series, 1948–2024, February 5, 2026 release, from the official ANES website.
2. Place `anes_timeseries_cdf_stata_20260205.dta` inside the project's `data/` folder.
3. Open RStudio and set the working directory to the project folder.
4. Install the required R packages, including `haven` and `tidyselect`.
5. Run:

```r
source("scripts/GVPT628_Analysis.R")
```

6. The script generates six CSV tables and four figures in `GVPT628_R_results/`.
7. To reproduce the Quarto report using the newly generated outputs, copy the CSV files into `tables/` and the PNG figures into `figures/`, then render `analysis.qmd`.

The original ANES dataset is not included in this repository.

## References

American National Election Studies (ANES). 2026. *ANES Cumulative Time Series, 1948–2024.*

Abramowitz, Alan I., and Kyle L. Saunders. 2008. “Is Polarization a Myth?”

Fiorina, Morris P., Samuel J. Abrams, and Jeremy C. Pope. 2005. *Culture War? The Myth of a Polarized America.*

Levendusky, Matthew S. 2009. *The Partisan Sort: How Liberals Became Democrats and Conservatives Became Republicans.*
