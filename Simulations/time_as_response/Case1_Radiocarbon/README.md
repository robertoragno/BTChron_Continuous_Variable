# Case 1 — Radiocarbon, time as response

The same dating situation as Case 1 time as predictor (calibrated 14C dates),
with time as the response: the date changes with a measured value known exactly,
date = intercept + slope × value. The setup follows the reference
measurement_error_example.R.

## Contents
- [How the data is generated](#how-the-data-is-generated)
- [Results](#results)
- [Comparison with the Nimble model](#comparison-with-the-nimble-model)
- [Files](#files)

## How the data is generated

For each dataset (`scripts/02_recovery_study.R`, dating step in
`shared/dating/case1_radiocarbon.R`):

1. Values drawn evenly between 0 and 1000.
2. True dates = intercept + slope × value + noise. Across the values the trend
   moves the date by 25-75% of a 400-year window; the noise sd is 5-20% of the
   window. Dates are centred on the window.
3. Each true date becomes a 14C age with a lab error and is calibrated with
   IntCal20.

Two windows: the Hallstatt plateau (800-400 BCE) and a steep section of the
curve (1600-1200 BCE). The design (`scripts/01_design.R`), 100 datasets per
setting:

| Sweep | Varies |
|---|---|
| core | dataset size 50, 100, 200, 500; slope random or zero; plateau, lab error 30 |
| factor | lab error 15, 30, 50 crossed with window; N = 200 |

## Results

Run of 2026-10-07/10: 1400 datasets, 4200 fits (midpoint, calibrated median and
full distribution), none failed. The factor sweep also simulates lab error 30 on
the plateau at N = 200, the reference setting the core already has. Since 17 Nov
2026 `03_recovery_plots.R` drops this repeat and reads the sweep against the core
datasets with N = 200, as in Case 2, so the results use 1300 datasets (3900 fits).
158 full-distribution fits did not converge (R-hat above 1.05), all on the
plateau: 100 with a zero slope and 58 with a weak trend (the trend moves the date
by 15% of the window on average, against 33% for the converged plateau datasets).
Their results are shown separately, and every summary below uses converged
datasets only.

Headline, as in the other cases: the core datasets with a real slope (plateau,
lab error 30, N 50 to 500), 360 converged of 400:

| | Slope ratio | Coverage | σ bias (yr) |
|---|---|---|---|
| Midpoint | 0.29 | 0.008 | −0.9 |
| Calibrated median | 0.45 | 0.05 | +21 |
| Full distribution | 0.94 | 0.90 | −2.6 |

The steep section is not in the core. Plateau against steep section on matched
datasets, the lab error sweep (N 200, lab error 15, 30 and 50; on the plateau,
lab error 30 comes from the core; 277 converged plateau datasets, 300 steep):

| | Plateau: slope ratio | coverage | σ bias (yr) | Steep: slope ratio | coverage | σ bias (yr) |
|---|---|---|---|---|---|---|
| Midpoint | 0.31 | 0.00 | +3.8 | 1.06 | 0.76 | +25.5 |
| Calibrated median | 0.44 | 0.00 | +23.0 | 1.04 | 0.82 | +23.9 |
| Full distribution | 0.96 | 0.87 | −2.0 | 1.00 | 0.93 | +0.1 |

On the plateau, point dates recover a third to a half of the slope and their
intervals almost never contain it. On the steep section all methods recover the
slope, but point dates overestimate σ by about 25 yr. The full distribution
recovers the slope and σ in both windows.

A larger lab error makes point dates worse on the plateau (midpoint slope ratio
0.40, 0.29, 0.23 at lab error 15, 30, 50) and on the steep section steepens the
midpoint slope (0.99, 1.04, 1.15). The full distribution stays close to 1 (plateau
1.00, 0.97, 0.92; steep section 1.00, 0.99, 1.00).

On the core headline, the 90% interval contains the true σ in 90% of datasets
with the full distribution, 29% with the midpoint and 13% with the median. With
no real trend, it excludes zero in 3% (full distribution), 11% (median) and 13.5%
(midpoint) of datasets.

The 58 non-converged plateau datasets with a real slope give a slope ratio of
0.59 and coverage of 0.78 with the full distribution.

Every chain starts near a flat trend with σ about 100 yr. With Stan's default
random starts, 326 fits did not converge; most had one chain trapped in a minor
peak of the posterior. That run is in `output/archive/run_2026-10-06_random_inits/`.

![Recovery, core datasets](figures/recovery_summary.png)

![Plateau against steep section](figures/recovery_by_window.png)

![Recovery by lab error](figures/recovery_by_lab_error.png)

## Comparison with the Nimble model

`scripts/checks/00_compare_nimble.R` fits 10 plateau and 10 steep-section
datasets with the Nimble model and with the Stan model (run before the
starting values were added). The slopes agree, and the posterior dates of single
samples agree in 19 of the 20 datasets. In the one exception (plateau, dataset
10) Nimble settled on an almost flat trend with σ of 20 yr against a true 70 yr;
Stan's slope was closer to the truth. Figures in `figures/checks/`.

## Files

Run in order: `01` → `02` → `03`.

| File | What it does |
|---|---|
| `scripts/01_design.R` | builds `data/design.csv` |
| `scripts/02_recovery_study.R` | fits the three methods to every dataset; about three days on 47 workers |
| `scripts/03_recovery_plots.R` | `output/recovery_metrics.csv` and the figures |
| `scripts/checks/00_compare_nimble.R` | the comparison with the Nimble model |
