# Case 3 — Overlapping phases

## Contents
- [The archaeological case](#the-archaeological-case)
- [How the data is generated](#how-the-data-is-generated)
- [Feeding the models](#feeding-the-models)
- [Results](#results)
- [Figures](#figures)
- [Files](#files)

## The archaeological case

This case covers finds dated to phases that overlap, as ceramic phases often
do. For instance, a sherd whose type is attested in both "Phase II" and
"Phase III" and is assigned to one of them. The find is reported with the
range of the phase it was assigned to and a measured value.

Unlike Case 2, all finds in a dataset share the same phases. We test whether
the trend can be recovered when the recorded phase window is wider than the
phase and some finds are given the neighbouring phase, and whether a model
given the full probability distribution (flat over the phase window) does
better than a model that uses midpoints.

## How the data is generated

For each dataset, in `shared/dating/case3_overlapping_phases.R`:

1. The study period (100-900) is split into K phases (5 to 10) of random
   length. How uneven the lengths are is set by `alpha_conc`, drawn per dataset.
2. Each phase's recorded window is stretched past its boundaries by `overlap`
   times its own length, half on each side. At 0 the phases just touch. The
   first and last windows run past the study period.

For each find:

3. A true date, evenly spread across the period.
4. If the date falls where two windows overlap, the find is assigned to the
   earlier phase with probability `assign_p` (0.5 is a coin flip, lower values
   push finds to the later phase).
5. A measured value, `intercept + slope * true date + noise`.

The design (`scripts/01_design.R`), 100 datasets per setting, 1500 in total:

| Sweep | Varies |
|---|---|
| core | dataset size 50, 100, 200, 500; slope random or zero; at overlap 0.5, assign_p 0.2 |
| factor | overlap 0, 0.25, 0.5 crossed with assign_p 0.5, 0.35, 0.2; at N = 200 |

The sweep also simulates the reference setting (overlap 0.5, assign_p 0.2, N = 200), which the core
already has. Since 17 Nov 2026 `03_recovery_plots.R` drops this repeat and reads the sweep
against the core datasets with N = 200, as in Case 2, so the results use 1400
datasets (2800 fits).

assign_p does nothing without overlap, so overlap 0 appears once.

## Feeding the models

Both fits use the same model (`shared/models/linear_dates.stan`) and see each
find's phase window and measured value, not the true date. The midpoint model places each find at the centre of its window. The
full-distribution model spreads it evenly across the window, on a 5-year grid.
The median is not fitted: for a flat window it equals the midpoint.

The grid is padded by 249 yr on each side so no stretched window is cut.

![One simulated dataset per overlap level](figures/dataset_anatomy.png)

## Results

Recovery study rerun on 2026-10-01 with the shared model; the numbers match the
September run within sampling noise.

Overlap does not flatten the midpoint slope. With plain least squares the
midpoint slope ratio stays between 0.991 and 0.999 at every overlap and
assign_p (`scripts/checks/00_check.R`, median of 200 datasets per setting). A low assign_p shifts the dates a phase
keeps by about the same number of years in every phase, which moves the
intercept, not the slope.

Across the sweep settings (N = 200) the midpoint model overestimates sigma (by
0.31 to 0.52): its 90% interval contains the true sigma in 36-56% of datasets.
The full-distribution model does better (72-94%), slightly underestimating sigma
when phases overlap (by up to 0.16).

The full-distribution model flattens the slope instead. At assign_p 0.5 the
slope ratio is 1.00 without overlap, 0.99 at overlap 0.25 and 0.94 at 0.5, and
slope coverage drops from 0.92 to 0.65. The midpoint stays at 0.98-1.00. The cause is the shape
of the window. Inside a stretched window the true dates are not flat: the shared
strips hold about half as many as the phase's own span, since the other half go
to the neighbouring phase. The midpoint only uses the centre, which does not
move. The full-distribution model uses the whole (wrong) flat shape. Given the
true shape instead, its slope ratio went from 0.95 to 1.00 and coverage from 0.71
to 0.90 (`scripts/checks/01_check_window_shape.R`, 100 core datasets with N = 500
at overlap 0.5, assign_p 0.2). The size of the effect depends on how
far the windows are stretched, which is a choice of this simulation.

With no real trend, the 90% interval excludes zero in 12% of datasets for both
models, against 10% expected.

All fits converge (R-hat at most 1.02).

An earlier version cut the first and last windows at the period edges. That
inflated the midpoint slope (ratio about 1.07 at overlap 0.5) and was dropped.

![Recovery by overlap](figures/recovery_by_overlap.png)

![One dataset fitted by both models](figures/single_fit_comparison.png)

## Figures

| File | Shows |
|---|---|
| `figures/dataset_anatomy.png` | one dataset per overlap level, before any fitting |
| `figures/single_fit_comparison.png` | one dataset at overlap 0.5, assign_p 0.5, both models |
| `figures/recovery_summary.png` | core sweep, random slope |
| `figures/recovery_by_overlap.png` | recovery by overlap, at assign_p 0.5 |
| `figures/checks/` | dataset size, assign_p at overlap 0.5, true dates kept by one phase |

## Files

Run in order: `01` → `02` → `03`, then `04`.

| File | What it does |
|---|---|
| `shared/dating/case3_overlapping_phases.R` | draws the phases, stretches their windows and assigns each find to a phase |
| `scripts/01_design.R` | builds the list of datasets to simulate, `data/design.csv` |
| `scripts/02_recovery_study.R` | fits both methods to every dataset; about 4.5 h on 24 workers |
| `scripts/03_recovery_plots.R` | `output/recovery_metrics.csv`, the figures and `dataset_anatomy.png` |
| `scripts/04_single_fit.R` | `single_fit_comparison.png` |
| `scripts/checks/00_check.R` | midpoint slope ratio without Stan, and `check_depletion.png` |

Older runs are in `output/archive/`.
