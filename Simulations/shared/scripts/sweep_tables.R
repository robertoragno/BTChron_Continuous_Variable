# Results of the factor sweeps, for the ESM: one table per
# case with every level of every sweep. Read from each case's data/design.csv
# and output/recovery_results.csv.
#
# Same metrics as the recovery_plots scripts of each case: slope ratio (slope of
# a regression of the estimated on the true slopes), coverage of the 90%
# interval, mean bias in sigma. As in the paper, the reference level of each
# sweep is taken from the core datasets with N = 200 and a random slope, and the
# repeated reference datasets of Cases 1, 3 and 4 are not used. Case 2 uses
# replicates 1-100. Unlike the per-case figures, Case 3 shows the whole grid of
# overlap and assignment probability.
#
# Writes output/sweep_tables_time_as_predictor.csv and prints the LaTeX rows.
library(here)

# Run with the direction as argument: Rscript sweep_tables.R time_as_response
direction <- "time_as_predictor"
if (length(commandArgs(trailingOnly = TRUE)) > 0) direction <- commandArgs(trailingOnly = TRUE)[1]
model.names <- c(midpoint = "Midpoint", median = "Calibrated median", marginal = "Full distribution")

read_case <- function(case)
{
	design <- read.csv(here("Simulations", direction, case, "data", "design.csv"))
	results <- read.csv(here("Simulations", direction, case, "output", "recovery_results.csv"))
	x <- merge(results, design)
	x <- x[x$slope_condition == "random" & x$rep <= 100, ]
	# As in the per-case scripts, a dataset is used only if its full-distribution
	# fit converged (R-hat below 1.05); this removes nothing with time as predictor
	full <- x[x$model == "marginal", ]
	x <- x[x$dataset_id %in% full$dataset_id[full$max_rhat < 1.05], ]
	x$true <- x$slope_med - x$slope_err
	x
}

# One row of metrics for each level and model
summarise_sweep <- function(x, case, sweep, level)
{
	out <- data.frame()
	for (l in unique(level))
	{
		for (m in c("midpoint", "median", "marginal"))
		{
			s <- x[level == l & x$model == m, ]
			if (nrow(s) == 0) next
			out <- rbind(out, data.frame(case = case, sweep = sweep, level = l, model = model.names[m],
			                             n = nrow(s),
			                             slope_ratio = round(coef(lm(slope_med ~ true, data = s))[2], 2),
			                             coverage = round(mean(s$slope_cov90), 2),
			                             sigma_bias = round(mean(s$sigma_err), 2)))
		}
	}
	out
}

tables <- data.frame()

# Case 1: lab error x window
x <- read_case("Case1_Radiocarbon")
reference <- x[x$sweep == "core" & x$N == 200, ]
lab <- x[x$sweep == "factor" & !(x$lab_error == 30 & x$window == "plateau"), ]
lab <- rbind(lab, reference)
lab <- lab[order(lab$window, lab$lab_error), ]
lab.level <- paste0(ifelse(lab$window == "plateau", "Plateau", "Steep section"), ", lab error ", lab$lab_error)
tables <- rbind(tables, summarise_sweep(lab, "Case 1", "Laboratory error", lab.level))

# Case 2: proportion coarse, coarse width, precision trend
x <- read_case("Case2_IndependentRanges")
reference <- x[x$sweep == "core" & x$N == 200, ]
prop <- rbind(x[x$sweep == "prop", ], reference)
prop <- prop[order(prop$prop_coarse_samples), ]
tables <- rbind(tables, summarise_sweep(prop, "Case 2", "Coarsely dated",
                                        paste0(100 * prop$prop_coarse_samples, "%")))
width <- rbind(x[x$sweep == "width", ], reference)
width <- width[order(width$coarse_frac), ]
tables <- rbind(tables, summarise_sweep(width, "Case 2", "Coarse range",
                                        paste0(100 * width$coarse_frac, "% of the period")))
precision <- rbind(reference, x[x$sweep == "precision", ])
tables <- rbind(tables, summarise_sweep(precision, "Case 2", "Precision trend",
                                        ifelse(precision$precision_trend == 0, "None", "80% to 20% coarse")))

# Case 3: overlap x assignment probability, the whole grid
x <- read_case("Case3_OverlappingPhases")
reference <- x[x$sweep == "core" & x$N == 200, ]
grid <- x[x$sweep == "factor" & !(x$overlap == 0.5 & x$assign_p == 0.2), ]
grid <- rbind(grid, reference)
grid <- grid[order(grid$overlap, -grid$assign_p), ]
grid.level <- ifelse(grid$overlap == 0, "Overlap 0",
                     paste0("Overlap ", grid$overlap, ", assignment ", grid$assign_p))
tables <- rbind(tables, summarise_sweep(grid, "Case 3", "Overlap and assignment", grid.level))

# Case 4: largest number of merged phases
x <- read_case("Case4_MergedPhases")
reference <- x[x$sweep == "core" & x$N == 200, ]
merged <- rbind(x[x$sweep == "merge" & x$merge_max != 3, ], reference)
merged <- merged[order(merged$merge_max), ]
tables <- rbind(tables, summarise_sweep(merged, "Case 4", "Merged phases",
                                        paste("Up to", merged$merge_max)))

rownames(tables) <- NULL
print(tables)
dir.create(here("Simulations", "shared", "output"), showWarnings = FALSE)
write.csv(tables, here("Simulations", "shared", "output", paste0("sweep_tables_", direction, ".csv")),
          row.names = FALSE)

# LaTeX rows: one row per level, one cell per model ("slope ratio / coverage / bias in sigma")
fmt <- function(v) ifelse(round(v, 2) == 0, "0.00", sub("^-", "$-$", sprintf("%+.2f", v)))
for (case in unique(tables$case))
{
	cat("\n%", case, "\n")
	t <- tables[tables$case == case, ]
	for (l in unique(t$level))
	{
		cells <- c()
		for (m in model.names[c("midpoint", "median", "marginal")])
		{
			s <- t[t$level == l & t$model == m, ]
			if (nrow(s) == 1) cells <- c(cells, sprintf("%.2f / %.2f / %s", s$slope_ratio, s$coverage, fmt(s$sigma_bias)))
			if (nrow(s) == 0 & case == "Case 1") cells <- c(cells, "--")
		}
		cat(gsub("%", "\\\\%", l), "&", paste(cells, collapse = " & "), "\\\\\n")
	}
}
