# Prior on sigma, time as response

In Case 3 with time as response, the full distribution estimated sigma below half its true value in 89 datasets. This folder checks whether the exponential(1) prior on sigma, which has its highest density at zero, is responsible (ESM, Simulation details and fits).

- `models/linear_dates_response_gamma.stan`: `linear_dates_response.stan` with `s ~ gamma(2, 2)`, which has the same mean and zero density at zero.
- `scripts/01_pick_datasets.R`: the 89 datasets plus 100 others (50 with a random slope, 50 with a zero slope). Writes `output/datasets.csv`.
- `scripts/02_run_gamma.R`: refits them with the same seeds as the main study. Writes `output/gamma_results.csv`.
- `scripts/03_compare_gamma.R`: compares them with the main fits.

189 fits. The median sigma estimate among the 89 datasets was 0.39 of the true value with both priors, and slope coverage and interval width were the same to two decimals.
