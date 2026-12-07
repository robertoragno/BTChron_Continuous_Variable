# Why is coverage below 0.90? For each case and model, coverage is recomputed
# after removing the average bias in the slope: each estimate is compared with
# slope ratio x true slope instead of the true slope. If coverage then returns
# to about 0.90, the intervals have the right width and the shortfall comes
# from the bias. If it does not, the intervals are too narrow.
#
# Core datasets with a random slope (Case 2: replicates 1-100, as in the paper).
# The posterior sd is taken as the width of the 90% interval / 3.29, which
# assumes a roughly normal posterior. Prints the table and writes it to
# output/coverage_bias_check_<direction>.csv.
library(here)

direction <- "time_as_predictor"
cases <- c("Case1_Radiocarbon", "Case2_IndependentRanges", "Case3_OverlappingPhases", "Case4_MergedPhases")
model.names <- c(midpoint = "Midpoint", median = "Calibrated median", marginal = "Full distribution")

out <- data.frame()
for (case in cases)
{
	design <- read.csv(here("Simulations", direction, case, "data", "design.csv"))
	results <- read.csv(here("Simulations", direction, case, "output", "recovery_results.csv"))
	x <- merge(results, design[, c("dataset_id", "sweep", "slope_condition", "rep")])
	x <- x[x$sweep == "core" & x$slope_condition == "random" & x$rep <= 100, ]
	x$true <- x$slope_med - x$slope_err
	x$posterior.sd <- x$slope_width90 / 3.29
	for (m in unique(x$model))
	{
		s <- x[x$model == m, ]
		ratio <- coef(lm(slope_med ~ true, data = s))[2]
		z <- (s$slope_med - s$true) / s$posterior.sd
		z.no.bias <- (s$slope_med - ratio * s$true) / s$posterior.sd
		out <- rbind(out, data.frame(case = case, model = model.names[m], n = nrow(s),
		                             slope_ratio = round(ratio, 2),
		                             coverage = round(mean(s$slope_cov90), 2),
		                             coverage_no_bias = round(mean(abs(z.no.bias) < 1.645), 2),
		                             sd_z = round(sd(z), 2),
		                             sd_z_no_bias = round(sd(z.no.bias), 2)))
	}
}
rownames(out) <- NULL
print(out)
dir.create(here("Simulations", "shared", "output"), showWarnings = FALSE)
write.csv(out, here("Simulations", "shared", "output", paste0("coverage_bias_check_", direction, ".csv")),
          row.names = FALSE)
