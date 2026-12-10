# Compares the gamma(2, 2) fits with the exponential(1) fits of the main study
# (same datasets, same seeds). Run after 02_run_gamma.R has finished.
library(here)
case.dir <- here("Simulations", "time_as_response", "Case3_OverlappingPhases")
side.dir <- here("Simulations", "esm", "sigma_prior")

design <- read.csv(file.path(case.dir, "data", "design.csv"))
main <- read.csv(file.path(case.dir, "output", "recovery_results.csv"))
main <- main[main$model == "marginal", ]
gam <- read.csv(file.path(side.dir, "output", "gamma_results.csv"))
picked <- read.csv(file.path(side.dir, "output", "datasets.csv"))

# One row per dataset: exponential fit (e_) and gamma fit (g_)
cols <- c("dataset_id", "slope_med", "slope_cov90", "slope_width90", "sigma_med", "sigma_err", "max_rhat")
both <- merge(main[, cols], gam[, cols], by = "dataset_id", suffixes = c("_e", "_g"))
both <- merge(both, design[, c("dataset_id", "N", "slope_condition", "slope", "sigma")])
both <- merge(both, picked)
cat(nrow(both), "datasets with both fits\n\n")

# Summary by group: real or flat slope, collapsed in the main study or not
both$group <- paste(both$slope_condition, ifelse(both$collapsed, "collapsed", "not collapsed"))
for (g in sort(unique(both$group)))
{
	s <- both[both$group == g, ]
	cat(g, "(", nrow(s), "datasets )\n")
	cat("  sigma estimate / true sigma, median:  exponential",
	    round(median(s$sigma_med_e / s$sigma), 2), " gamma", round(median(s$sigma_med_g / s$sigma), 2), "\n")
	cat("  share with sigma under half the truth: exponential",
	    round(mean(s$sigma_med_e < 0.5 * s$sigma), 2), " gamma", round(mean(s$sigma_med_g < 0.5 * s$sigma), 2), "\n")
	cat("  90% slope coverage:                    exponential",
	    round(mean(s$slope_cov90_e), 2), " gamma", round(mean(s$slope_cov90_g), 2), "\n")
	cat("  mean 90% slope interval width:         exponential",
	    round(mean(s$slope_width90_e), 3), " gamma", round(mean(s$slope_width90_g), 3), "\n")
	cat("  fits with R-hat above 1.05:            exponential",
	    sum(s$max_rhat_e > 1.05), " gamma", sum(s$max_rhat_g > 1.05), "\n\n")
}

# Slope ratio on the real-slope datasets (picked sample, not the full design)
real <- both[both$slope_condition == "random", ]
cat("slope ratio, real-slope datasets (", nrow(real), "): exponential",
    round(coef(lm(slope_med_e ~ slope, data = real))[2], 2), " gamma",
    round(coef(lm(slope_med_g ~ slope, data = real))[2], 2), "\n")
