# Does the full-distribution model recover the slope on the steep section when
# it is told where the true dates lie?
#
# In the recovery study each calibrated date has a flat prior over the whole
# calendar, and on the steep section the full-distribution model flattens the
# slope as much as the medians do. Diagnostic 10 suggests the missing piece is a
# prior on where the dates lie as a group. Here the same datasets are refitted
# with each calibrated date set to zero outside the study window and
# renormalised. Everything else is as in 03_recovery_study.R.
#
# All datasets of the factor sweep: 100 per lab error and window (600 fits).
# The flat-prior fits of the same datasets are read from
# output/recovery_results.csv. A date with no probability inside the window
# cannot be restricted to it, and its dataset fails (one, dataset 1260).
#
#   Rscript Simulations/time_as_predictor/Case1_Radiocarbon/scripts/diagnostics/11_window_prior.R
library(here)
library(cmdstanr)
library(parallel)
library(rcarbon)

source(here("Simulations", "shared", "dating", "case1_radiocarbon.R"))

grid.step <- 5 # Years between candidate years
n.workers <- 40 # Fits run at the same time
case.dir <- here("Simulations", "time_as_predictor", "Case1_Radiocarbon")
output.file <- file.path(case.dir, "output", "diagnostics", "window_prior.csv")

design <- read.csv(file.path(case.dir, "data", "design.csv"))
design <- design[design$sweep == "factor", ]
model <- cmdstan_model(here("Simulations", "shared", "models", "linear_dates.stan"))

results <- mclapply(1:nrow(design), function(j)
{
	d <- design[j, ]
	sim <- simulate_c14(d$N, d$intercept, d$slope, d$sigma, c(d$window_start, d$window_end),
	                    d$lab_error, growth_ratio = d$growth_ratio, seed = d$seed)

	# Calibrate over the whole grid, then add up the yearly probabilities into
	# 5-year cells: one row per find, one column per grid year
	grid <- seq(d$time_ref_min, d$time_ref_min + d$time_ref_range, by = grid.step)
	cal <- calibrate(sim$CRA, sim$Error, calMatrix = TRUE, verbose = FALSE,
	                 timeRange = 1950 - c(min(grid) - grid.step, max(grid) + grid.step))
	years <- 1950 - as.numeric(rownames(cal$calmatrix))
	cell <- round((years - grid[1]) / grid.step) + 1
	on.grid <- cell >= 1 & cell <= length(grid)
	prob <- t(rowsum(cal$calmatrix[on.grid, ], cell[on.grid]))

	# The only change from the recovery study: no probability outside the window
	in.window <- grid >= d$window_start & grid <= d$window_end
	prob[, !in.window] <- 0
	prob <- prob / rowSums(prob)

	# Each find uses the shortest run of grid years holding 99.99% of its probability
	year <- matrix(grid, nrow = d$N, ncol = length(grid), byrow = TRUE)
	log_p <- log(prob)
	first <- rep(NA, d$N)
	last <- rep(NA, d$N)
	for (i in 1:d$N)
	{
		cum <- cumsum(prob[i, ])
		first[i] <- which(cum >= 0.00005)[1]
		last[i] <- which(cum >= 0.99995)[1]
	}

	dat <- list(n = d$N, n_years = ncol(year), y = sim$Value, year = year,
	            log_p = log_p, first = first, last = last,
	            centre = (d$window_start + d$window_end) / 2)
	fit <- model$sample(data = dat, chains = 4, parallel_chains = 1,
	                    iter_warmup = 500, iter_sampling = 500, adapt_delta = 0.95,
	                    seed = d$seed, refresh = 0, show_messages = FALSE,
	                    show_exceptions = FALSE)
	posterior <- as.data.frame(fit$draws(c("intercept", "slope", "sigma"), format = "draws_df"))

	out <- data.frame(dataset_id = d$dataset_id, model = "marginal_window")
	for (p in c("intercept", "slope", "sigma"))
	{
		q <- quantile(posterior[[p]], c(0.05, 0.25, 0.5, 0.75, 0.95))
		out[[paste0(p, "_med")]] <- q[3]
		out[[paste0(p, "_err")]] <- q[3] - d[[p]]
		out[[paste0(p, "_cov50")]] <- d[[p]] >= q[2] & d[[p]] <= q[4]
		out[[paste0(p, "_cov90")]] <- d[[p]] >= q[1] & d[[p]] <= q[5]
		out[[paste0(p, "_width90")]] <- q[5] - q[1]
	}
	out$n_divergent <- sum(fit$diagnostic_summary(quiet = TRUE)$num_divergent)
	out$max_rhat <- max(fit$summary(c("intercept", "slope", "sigma"))$rhat)
	out
}, mc.cores = n.workers, mc.preschedule = FALSE)

failed <- !sapply(results, is.data.frame)
cat(sum(failed), "of", length(results), "fits failed\n")
results <- do.call(rbind, results[!failed])
write.csv(results, output.file, row.names = FALSE)

# Compare with the flat-prior fits of the same datasets. Slope ratio is the
# slope of the estimated on the true slopes, as in the recovery plots.
flat <- read.csv(file.path(case.dir, "output", "recovery_results.csv"))
flat <- flat[flat$model == "marginal" & flat$dataset_id %in% results$dataset_id, ]
both <- rbind(flat[, names(results)], results)
both <- merge(both, design[, c("dataset_id", "window", "lab_error", "slope")])

cat("\nSlope ratio and 90% coverage, full-distribution model\n")
for (w in c("steep", "plateau"))
{
	for (m in c("marginal", "marginal_window"))
	{
		s <- both[both$window == w & both$model == m, ]
		ratio <- coef(lm(slope_med ~ slope, data = s))[2]
		cat(sprintf("%-8s %-16s n = %3d  slope ratio %.2f  coverage %.2f  sigma bias %+.2f\n",
		            w, m, nrow(s), ratio, mean(s$slope_cov90), mean(s$sigma_err)))
	}
}
