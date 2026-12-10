# Estimated distribution of the dates, Case 1

Checks whether estimating the distribution of the true dates removes the flattening of the full distribution on the steep section, time as predictor (ESM, radiocarbon dates on the plateau and on the steep section).

- `models/linear_dates_pop.stan`: `linear_dates.stan` with the true dates drawn from a normal distribution whose centre and spread are estimated.
- `scripts/run_pop.R`: refits the 200 datasets of the laboratory-error sweep with a laboratory error of 30 (100 per section). Writes `output/pop_results.csv`.
- `scripts/compare_pop.R`: compares them with the main fits.

200 fits, no divergent transitions, max R-hat 1.011. Steep section: slope ratio 0.83 to 0.98, coverage 0.43 to 0.87. Plateau: 0.99 to 1.20, coverage 0.86 to 0.60.

The flexible version reported in the ESM (40 fixed bumps with estimated weights) was run with an earlier version of the code, commit 5ee9fb4.
