# Volatility and Value-at-Risk for Gold (GLD): GARCH-family models

**Authors:** Alnur Zhussupov, Gulnara Sadykova
Course project for *Financial and Time Series Econometrics*, MSc Economics & Econometrics (LMEC), University of Bologna, December 2025.

## Question
How well do GARCH-type models describe the volatility of gold returns, and do they produce well-calibrated Value-at-Risk forecasts out of sample?

## Data
SPDR Gold Shares ETF (GLD), adjusted close from Yahoo Finance (`quantmod::getSymbols`), January 2015 to December 2025: 2,761 daily and 574 weekly observations. Returns are log differences. The data are downloaded when the script runs, so no data files are stored here.

## What the code does
1. **Stylized facts** (`code/part1_data_and_stylized_facts.R`): price and return plots, histograms against the normal, summary statistics, Jarque–Bera, Ljung–Box on returns and squared returns, ARCH-LM, ADF. LaTeX tables go to `tables/`, figures to `figures/`.
2. **Model selection and forecasting** (`code/part2_garch_forecast_var.R`):
   - estimate sGARCH(1,1)-Normal, sGARCH(1,1)-Student-t and GJR-GARCH(1,1)-Student-t on the first 2/3 of the sample and choose by AIC;
   - residual diagnostics (Ljung–Box on standardized and squared standardized residuals, ARCH-LM);
   - 1-step and 5-step conditional volatility forecasts;
   - 1-step VaR at 1% and 5% on the test sample, backtested with exceedance counts and the Kupiec unconditional coverage test.

## Main results
GJR-GARCH(1,1) with Student-t innovations has the lowest AIC at both frequencies.

| Model | AIC daily | AIC weekly |
|---|---|---|
| sGARCH(1,1) – Normal | −6.717 | −5.087 |
| sGARCH(1,1) – Student-t | −6.783 | −5.113 |
| **GJR-GARCH(1,1) – Student-t** | **−6.789** | **−5.120** |

- Volatility is highly persistent (α + β + γ/2 ≈ 0.99 at both frequencies) and tails are fat (Student-t shape ≈ 5.3 daily, 8.8 weekly).
- The asymmetry term γ is negative (−0.05 daily, −0.09 weekly). In the rugarch GJR parameterisation this means positive return shocks raise volatility more than negative ones, the "inverse leverage" pattern often reported for gold.
- The daily model leaves no remaining ARCH effects (ARCH-LM p ≈ 0.65). The weekly model shows some leftover heteroskedasticity.

VaR backtest on the test sample:

| Level | Daily exceedances (expected) | Kupiec p | Weekly exceedances (expected) | Kupiec p |
|---|---|---|---|---|
| 1% | 8 (9) | 0.684 | 1 (2) | 0.467 |
| 5% | 45 (46) | 0.879 | 8 (10) | 0.597 |

Correct coverage is not rejected at either level or frequency.

The full write-up, including a bootstrap likelihood-ratio test for ARCH(1) and its failure at the boundary (Andrews, 2000), is in `report/`.

## Figures
![Daily price and returns](figures/Fig1_Daily_Price_Returns.png)
![ACF of returns](figures/Fig3_ACF_Returns.png)

## How to run
From the repository root in R:
```r
install.packages(c("tidyverse","tidyquant","timetk","quantmod","tseries","moments",
                   "gridExtra","rugarch","zoo","FinTS","knitr","kableExtra"))
source("code/part1_data_and_stylized_facts.R")
source("code/part2_garch_forecast_var.R")
```
The download end date is fixed (`to = "2025-12-24"`) so the sample matches the report. Yahoo revises adjusted prices from time to time, so numbers may differ slightly.

## Repository structure
```
code/      R scripts (part 1: data and stylized facts; part 2: GARCH, forecasts, VaR)
figures/   figures used in the report
tables/    LaTeX summary tables
report/    PDF of the written assignment
```
