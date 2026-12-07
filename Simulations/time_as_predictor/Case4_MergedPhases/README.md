# Case 4 — Merged phases

## Contents
- [The archaeological case](#the-archaeological-case)
- [How the data is generated](#how-the-data-is-generated)
- [Feeding the models](#feeding-the-models)
- [Results](#results)
- [Figures](#figures)
- [Files](#files)

## The archaeological case

This case covers datasets where finds are dated on one phase scheme but at
different levels of detail. Some finds are dated to a single fine phase
("Late Roman 2"), others only to a broader period made of adjacent phases
("Late Roman"). This is common in excavation reports, where the usual choice is
to analyse the two groups separately or to drop the broadly dated finds.

We test whether both groups can go into one model, and whether a model given the
full probability distribution (flat over the phase or broad period) does better
than a model that uses midpoints.

The phases abut: each find draws its own run of adjacent phases, and there is
no fixed hierarchy of periods above them. Settled with the supervisor on
2026-09-22 (`Notes/supervisor_questions_2026-09-17.md`).

## How the data is generated

For each dataset, in `shared/dating/case4_merged_phases.R`:

1. The study period (100-900) is split into K fine phases (5 to 10) of random
   length. How uneven the lengths are is set by `alpha_conc`, drawn per dataset.

For each find:

2. A true date, evenly spread across the period.
3. A number of phases between 1 and `merge_max`. The find is dated to a run of
   that many adjacent phases that includes its own, placed at random around it.
   With 1 the find keeps its fine phase.
4. A measured value, `intercept + slope * true date + noise`.

Windows never leave the study period.

The design (`scripts/01_design.R`), 100 datasets per setting, 1100 in total:

| Sweep | Varies |
|---|---|
| core | dataset size 50, 100, 200, 500; slope random or zero; merge_max 3 |
| merge | merge_max 2, 3, 4; at N = 200 |

The sweep also simulates the reference setting (up to 3 phases, N = 200), which the core
already has. Since 17 Nov 2026 `03_recovery_plots.R` drops this repeat and reads the sweep
against the core datasets with N = 200, as in Case 2, so the results use 1000
datasets (2000 fits).

## Feeding the models

Both fits use the same model (`shared/models/linear_dates.stan`) and see each
find's window and measured value, not the true date. The midpoint fit places each
find at the centre of its window. The full-distribution fit spreads it evenly
across the window, on a 5-year grid. The median is not fitted: for a flat window
it equals the midpoint.

![One simulated dataset per merge level](figures/dataset_anatomy.png)

## Results

Recovery study rerun on 2026-10-06, with no phase longer than 60% of the period
(see below).

Both models recover the slope (slope ratio 1.01-1.05, coverage 0.79-0.88).

The midpoint model overestimates sigma, more so as broad periods get wider
(σ bias 0.44, 0.62 and 0.87 at merge_max 2, 3 and 4). Its 90% interval
contains the true sigma in about a third of datasets. The full-distribution
model recovers sigma (coverage 0.86-0.89).

With no real trend, the 90% interval excludes zero in 10% (midpoint) and 10%
(full distribution) of datasets, against 10% expected.

Phase lengths are capped at 60% of the period (`max_share` in
`shared/dating/case4_merged_phases.R`; uneven draws are redrawn). Without the
cap about 4% of datasets had one phase covering more than 90% of the period:
every find was then dated to nearly the whole period, the data could not tell a
rising trend from a falling one, and three datasets did not converge. Such phase
schemes were judged unrealistic. All fits now converge (R-hat at most 1.01, no
divergences). The uncapped run is in `output/archive/run_2026-10-01_uncapped/`.

![Recovery by merge level](figures/recovery_by_merge.png)

![One dataset fitted by both models](figures/single_fit_comparison.png)

## Figures

| File | Shows |
|---|---|
| `figures/dataset_anatomy.png` | one dataset per merge level, before any fitting |
| `figures/single_fit_comparison.png` | one dataset, both models |
| `figures/recovery_summary.png` | core sweep, random slope |
| `figures/recovery_by_merge.png` | recovery by merge_max |
| `figures/checks/` | dataset size |

## Files

Run in order: `01` → `02` → `03`, then `04`.

| File | What it does |
|---|---|
| `shared/dating/case4_merged_phases.R` | draws the fine phases and dates each find to a run of them |
| `scripts/01_design.R` | builds the list of datasets to simulate, `data/design.csv`, and checks the generator |
| `scripts/02_recovery_study.R` | fits both methods to every dataset; about an hour on 24 workers |
| `scripts/03_recovery_plots.R` | `output/recovery_metrics.csv`, the figures and `dataset_anatomy.png` |

Older runs are in `output/archive/`.
| `scripts/04_single_fit.R` | `single_fit_comparison.png` |
