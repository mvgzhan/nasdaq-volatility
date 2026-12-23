# Forecasting five sessions of NASDAQ volatility

**Which model best anticipates the next week of return variation?** In 100 non-overlapping validation windows, GARCH gave the lowest QLIKE loss. A simple rolling benchmark had the smallest absolute and root mean squared errors.

![Observed five-session variation and model forecasts during validation](results/validation_forecasts.png)

| Model | QLIKE ↓ | RMSE ↓ | MAE ↓ |
| --- | ---: | ---: | ---: |
| 20-session rolling mean | 0.351 | **11.06** | **7.59** |
| GARCH(1,1) | **0.333** | 11.15 | 7.66 |
| Regression tree | 0.428 | 17.80 | 9.36 |

QLIKE measures error relative to the forecast scale. RMSE gives large absolute misses more weight. The close ranking of the first two models makes the rolling estimate a useful benchmark for further experiments.

## Evaluation design

- **Target** — sum of squared daily log returns in percentage points over the next five trading sessions.
- **Training, 2015–2020** — fit the tree and estimate GARCH parameters. Every training outcome ends by the cutoff.
- **Validation, 2021–2022** — issue a forecast every five sessions using observations available at each origin.
- **Reserved, 2023–2025** — excluded from this pilot's model comparison.

## Run locally

Use R with the recommended package `rpart`. Run `Rscript nasdaq_volatility_pilot.R` to retrieve [NASDAQ Composite daily closes from FRED](https://fred.stlouisfed.org/series/NASDAQCOM) and write results to `nasdaq_pilot_results/`. For an offline run with a downloaded CSV, use `Rscript nasdaq_volatility_pilot.R NASDAQCOM.csv results`.

[Analysis code](nasdaq_volatility_pilot.R) · [Validation metrics](results/validation_metrics.csv) · [Sample and split details](results/pilot_summary.csv)

Data source: Nasdaq, Inc. via FRED. This repository contains the pilot code and selected results.
