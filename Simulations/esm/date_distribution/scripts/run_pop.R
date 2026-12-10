# Refits the Case 1 time-as-predictor datasets of the laboratory-error sweep
# (lab error 30, both sections) with linear_dates_pop.stan, full distribution
# only, using the same seeds as the recovery study.
library(here)
library(cmdstanr)
library(parallel)
library(rcarbon)

source(here("Simulations", "shared", "dating", "case1_radiocarbon.R"))

grid.step <- 5
n.workers <- 24
output.file <- here("Simulations", "esm", "date_distribution", "output", "pop_results.csv")

design <- read.csv(here("Simulations", "time_as_predictor", "Case1_Radiocarbon", "data", "design.csv"))
design <- design[design$sweep == "factor" & design$lab_error == 30 &
                 design$growth_ratio == 1 & design$slope_condition == "random", ]
cat("datasets:", nrow(design), "\n")
print(table(design$window))

model <- cmdstan_model(here("Simulations", "esm", "date_distribution", "models", "linear_dates_pop.stan"))

results <- mclapply(1:nrow(design), function(j)
{
	d <- design[j, ]
	sim <- simulate_c14(d$N, d$intercept, d$slope, d$sigma, c(d$window_start, d$window_end),
	                    d$lab_error, growth_ratio = d$growth_ratio, seed = d$seed)

	grid <- seq(d$time_ref_min, d$time_ref_min + d$time_ref_range, by = grid.step)
	cal <- calibrate(sim$CRA, sim$Error, calMatrix = TRUE, verbose = FALSE,
	                 timeRange = 1950 - c(min(grid) - grid.step, max(grid) + grid.step))
	years <- 1950 - as.numeric(rownames(cal$calmatrix))
	cell <- round((years - grid[1]) / grid.step) + 1
	on.grid <- cell >= 1 & cell <= length(grid)
	prob <- t(rowsum(cal$calmatrix[on.grid, ], cell[on.grid]))
	prob <- prob / rowSums(prob)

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
	posterior <- as.data.frame(fit$draws(c("intercept", "slope", "sigma", "mu_t", "tau_t"),
	                                     format = "draws_df"))

	out <- data.frame(dataset_id = d$dataset_id, model = "marginal_pop")
	for (p in c("intercept", "slope", "sigma"))
	{
		q <- quantile(posterior[[p]], c(0.05, 0.25, 0.5, 0.75, 0.95))
		out[[paste0(p, "_med")]] <- q[3]
		out[[paste0(p, "_err")]] <- q[3] - d[[p]]
		out[[paste0(p, "_cov50")]] <- d[[p]] >= q[2] & d[[p]] <= q[4]
		out[[paste0(p, "_cov90")]] <- d[[p]] >= q[1] & d[[p]] <= q[5]
		out[[paste0(p, "_width90")]] <- q[5] - q[1]
	}
	out$mu_t_med  <- median(posterior$mu_t)
	out$tau_t_med <- median(posterior$tau_t)
	out$n_divergent <- sum(fit$diagnostic_summary(quiet = TRUE)$num_divergent)
	out$max_rhat <- max(fit$summary(c("intercept", "slope", "sigma", "mu_t", "tau_t"))$rhat)
	out
}, mc.cores = n.workers)

failed <- !sapply(results, is.data.frame)
cat(sum(failed), "of", length(results), "fits failed\n")
write.csv(do.call(rbind, results[!failed]), output.file, row.names = FALSE)
cat("wrote", output.file, "\n")
