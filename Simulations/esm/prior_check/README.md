# Prior check, time as predictor

Checks whether the priors of `linear_dates.stan` affect the results (ESM, Simulation details and fits).

In 9-21% of the datasets, the true value at the centre of the period lies beyond two prior standard deviations of `a ~ normal(0, 10)`. Up to 100 of these datasets per case (core design, random slope) were refitted with every prior ten times wider, using the same seeds as the main study.

- `models/linear_dates_wide.stan`: `linear_dates.stan` with `a ~ normal(0, 100)`, `slope100 ~ normal(0, 50)` and `sigma ~ exponential(0.1)`.
- `scripts/run_Case1_Radiocarbon.R`, `scripts/run_Case2_IndependentRanges.R`: refit the selected datasets with all models.
- `scripts/compare.R`: compares them with the main fits; output in `output/compare.txt`.

500 fits, max R-hat 1.012. Slope ratios changed by at most 0.003, coverage by at most 0.03 and interval widths by about 1%. Sigma was 0.02-0.03 higher with the wider prior.
