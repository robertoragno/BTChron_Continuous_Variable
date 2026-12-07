# Case 1 — Radiocarbon

## Contents
- [The archaeological case](#the-archaeological-case)
- [How the data is generated](#how-the-data-is-generated)
- [Feeding the models](#feeding-the-models)
- [Results](#results)
- [Figures](#figures)
- [Files](#files)

## The archaeological case

This is the case of samples dated by radiocarbon. Each sample has a measured
value and a calibrated date, which is a probability distribution over calendar
years. Unlike the other cases, the date is not a range known to contain the true
date: it is peaked, often has several peaks, and comes from a noisy measurement.

We test whether the trend can be recovered from calibrated dates, and whether a
model given the full calibrated distribution performs better than models that use
the midpoint of the 95% range or the calibrated median. This is the only case
where midpoint and median are different numbers.

## How the data is generated

For each sample, in `shared/dating/case1_radiocarbon.R`:

1. A true date in the study window. Evenly spread, or denser towards the end
   (`growth_ratio`).
2. A radiocarbon age: the IntCal20 value at that date plus noise. The noise
   combines the lab error and the error of the curve itself (about 12-16 yr in
   these windows), because `rcarbon::calibrate()` assumes both.
3. A measured value, `intercept + slope * true date + noise`.

Two windows of 400 yr:

| Window | Mean 95% range | Median vs midpoint |
|---|---|---|
| 800-400 BCE, Hallstatt plateau | 223 yr | 45 yr apart on average, 98 max |
| 1600-1200 BCE, steep section | 147 yr | 9 yr apart on average, 25 max |

On the plateau calibrated dates are wide and a single date can have its 95% range
split in four. On the steep section they are narrow and have one peak.

The design (`scripts/01_design.R`), 100 datasets per setting, 1600 in total:

| Sweep | Varies |
|---|---|
| core | dataset size 50, 100, 200, 500; slope random or zero; on the plateau |
| factor | lab error 15, 30, 50 crossed with window; N = 200 |
| deposition | samples 4 times denser at the end, both windows |

The factor sweep also simulates lab error 30 on the plateau at N = 200, which is
the reference setting the core already has. Since 17 Nov 2026 `04_recovery_plots.R`
drops this repeat (100 datasets) and reads the sweep against the core datasets
with N = 200, as in Case 2. The results below use 1300 datasets (3900 fits), plus
the 200 deposition datasets (600 fits) for the deposition check.

Limitation: curve error is drawn independently for each date. In reality one
IntCal20 error moves neighbouring dates together, and no model here can absorb that.

## Feeding the models

Dates are calibrated with `rcarbon::calibrate()`, once per dataset, and all three
fits see the same calibrated dates. All three use the same model
(`shared/models/linear_dates.stan`).

The midpoint model uses the centre of the 95% range (on average the range keeps
97.5% of the calibrated probability). The median model uses the calibrated median.
The full-distribution model gets the whole calibrated distribution on a 5-year
grid, gaps between peaks included.

`rcarbon` calibrates with a flat prior over the whole calibration curve, so the
model is not told the study window. The grid is padded by 588 yr on each side (the
widest calibrated date over both windows and all lab errors) so no date is cut.

![One simulated dataset per window](figures/dataset_anatomy.png)

## Results

Recovery study rerun on 2026-10-01 with the shared model (it matches the
2026-09-08 run within sampling noise), uniform deposition only. Summaries
recomputed on 17 Nov 2026 without the repeated reference setting.

Headline, as in the other cases: the core datasets with a real slope (plateau,
lab error 30, N 50 to 500, 400 datasets).

| Model | Slope ratio | Coverage | σ bias |
|---|---|---|---|
| Midpoint | 1.16 | 0.78 | +0.42 |
| Calibrated median | 0.83 | 0.66 | +0.38 |
| Full distribution | 0.97 | 0.83 | -0.04 |

The steep section is not in the core. Plateau against steep section on matched
datasets, the lab error sweep (N 200, lab error 15, 30 and 50, 300 datasets per
window; on the plateau, lab error 30 comes from the core):

| Model | Plateau: slope ratio | coverage | σ bias | Steep: slope ratio | coverage | σ bias |
|---|---|---|---|---|---|---|
| Midpoint | 1.05 | 0.82 | +0.49 | 0.80 | 0.44 | +0.14 |
| Calibrated median | 0.81 | 0.62 | +0.46 | 0.82 | 0.47 | +0.14 |
| Full distribution | 0.94 | 0.80 | +0.02 | 0.83 | 0.49 | +0.01 |

On the plateau the three models separate. The full-distribution model recovers the
slope and sigma, the midpoint steepens the slope and the median flattens it. No
model reaches 0.90 coverage.

Slope bias (mean error) is close to zero for every model, because true slopes lie
on both sides of zero and flattening or steepening cancels out. That is why the
slope ratio is reported. In typical error (RMSE, in 10⁻³ per year, core) the
full-distribution model is best on the plateau: 3.73, against 4.41 for the median
and 6.05 for the midpoint. Its 90% intervals are about as wide as the median
model's (8.83 against 8.90) and much narrower than the midpoint's (13.92). On
the steep section the three models barely differ (RMSE 3.60-3.97).

On the steep section all three flatten the slope. Each calibrated date spreads
past the edges of where the samples really are, nothing ties the dates together,
so the dates look more spread out than they are and the slope flattens.
A diagnostic run in September 2026 tested this (steep section, 120 datasets per setting):

| Condition | Lab error 15: slope ratio | coverage | Lab error 50: slope ratio | coverage |
|---|---|---|---|---|
| true dates | 1.01 | 0.88 | 1.01 | 0.92 |
| full distribution, as in the study | 0.94 | 0.73 | 0.73 | 0.23 |
| study window given | 1.02 | 0.88 | 1.01 | 0.90 |
| date distribution estimated, single normal | 1.02 | 0.86 | 1.01 | 0.92 |

The last two rows are diagnostics, not the result. "Study window given" cuts
each date at the true window edges, which uses information a real analyst does
not have. "Date distribution estimated" gives the dates a shared distribution
whose shape is learnt from the data, and never sees the window. In this run
(`06_`, 9 Sep) that distribution was a single normal curve. Both remove the
flattening on the steep section, which confirms that the spread past the edges
is what causes it.

The model is not told the study period, since the period is an inclusion
criterion (supervisor, 2026-09-22, `Notes/supervisor_questions_2026-09-17.md`),
so the flattening on the steep section stands as a result and is reported as a
limitation. Whether estimating a distribution for the dates is acceptable is
still to ask.

The single normal came out too narrow on the plateau, so it was replaced by a
free shape made of 40 fixed bumps whose weights are estimated
(now in `Simulations/archive/period_model/`). Rerun on the whole design (`07_`,
28 Sep). The table compares the two windows on the same datasets, the lab error
sweep (N 200, lab error 15, 30 and 50, 300 datasets per window), since the
plateau alone also has the dataset size and zero-slope sweeps. It fixes the
steep section but steepens the plateau:

| Model | Plateau: slope ratio | coverage | Steep: slope ratio | coverage |
|---|---|---|---|---|
| midpoint | 1.07 | 0.81 | 0.80 | 0.43 |
| calibrated median | 0.82 | 0.61 | 0.82 | 0.47 |
| full distribution, as in the study | 0.95 | 0.84 | 0.83 | 0.49 |
| date distribution estimated, 40 bumps | 1.14 | 0.84 | 1.00 | 0.90 |

The single normal gave 1.32 on the plateau on the same datasets, so the free
shape halves the overcorrection but does not remove it. The estimated
distribution is probably still too narrow on the plateau, squeezing the dates
together (not checked, the run did not save it). It does not make up trends: with a true slope of zero, 13%
of datasets exclude zero against 14% for the full distribution. It is slow (79
hours for the full design). Dropped after the meeting of 2 October; the model,
scripts `06_` and `07_` and their results are in `Simulations/archive/period_model/`.

Four times denser deposition at the end changes nothing we can detect with 100
datasets per setting. With no real trend, the 90% interval excludes zero in 13%
(midpoint), 14% (median) and 13% (full distribution) of datasets, against 10%
expected.

### Side tests

Three quick tests from the meeting of 18 Sep, on single datasets (details in
`Notes/`):

- Reversed (`08_`): the date as the response of a value known exactly, following
  the reference measurement_error_example.R. On the plateau the regression on median
  calibrated dates halves the slope (0.14 against a true 0.27), the Nimble model
  with the full calibrated dates gets 0.24.
- One date fixed to a constant (`09_`): replacing one sample's calibrated date
  with a single year changes the total log likelihood by about that sample's
  term alone. A wrong year moves the slope by about two thirds of its posterior
  SD and raises sigma.
- Which kind of error a calibrated date carries (`10_`, no model fitted): on the
  steep section calibrated dates are more spread out than the true dates
  (classical-like), on the plateau they are squeezed together (Berkson-like).
  Spreading hurts when the date is the predictor, squeezing hurts when it is the
  response. The expected slope ratios reproduce the fitted ones (0.83 steep,
  1.11 plateau midpoint, 0.51 reversed).

![Recovery by lab error](figures/recovery_by_lab_error.png)

![One dataset on the plateau, fitted by each model](figures/single_fit_comparison.png)

![One dataset on the steep section, fitted by each model](figures/single_fit_comparison_steep.png)

## Figures

| File | Shows |
|---|---|
| `figures/dataset_anatomy.png` | one dataset per window, before any fitting |
| `figures/single_fit_comparison.png` | one dataset on the plateau, fitted on midpoints, calibrated medians and the full calibrated distributions (drawn in panel C) |
| `figures/single_fit_comparison_steep.png` | the same for the steep section |
| `figures/recovery_summary.png` | headline result, core datasets with a real slope |
| `figures/recovery_by_lab_error.png` | recovery by lab error and window |
| `figures/recovery_by_window.png` | plateau against steep section on the lab error sweep |
| `figures/checks/` | calibrated dates overview, dataset size, deposition |

## Files

Run in order: `01` → `03` → `04`, then `02` and `05`.

| File | What it does |
|---|---|
| `shared/dating/case1_radiocarbon.R` | draws true dates and turns each into a radiocarbon age |
| `scripts/01_design.R` | builds the list of datasets to simulate, `data/design.csv` |
| `scripts/02_figures.R` | `dataset_anatomy.png` and `checks/overview.png` |
| `scripts/03_recovery_study.R` | calibrates each dataset and fits the three methods; about 4.5 h on 24 workers |
| `scripts/04_recovery_plots.R` | `output/recovery_metrics.csv` and the figures |
| `scripts/05_single_fit.R` | `single_fit_comparison.png` and `single_fit_comparison_steep.png` |
| `scripts/diagnostics/10_calibrated_error_type.R` | which kind of error a calibrated date carries, and the slope ratios that implies in both directions |

Older runs are in `output/archive/`, diagnostic results in `output/diagnostics/`.
