# Refits the picked Case 3 time-as-response datasets with the full distribution
# and the gamma(2, 2) prior on sigma. Same datasets, same seeds and same dating
# step as time_as_response/Case3_OverlappingPhases/scripts/02_recovery_study.R,
# so each fit can be compared with the one made with the exponential prior.
# Writes output/gamma_results.csv.
library(here)
library(cmdstanr)
library(parallel)

source(here("Simulations", "shared", "dating", "case3_overlapping_phases.R"))

n.workers <- 40
case.dir <- here("Simulations", "time_as_response", "Case3_OverlappingPhases")
side.dir <- here("Simulations", "esm", "sigma_prior")

design <- read.csv(file.path(case.dir, "data", "design.csv"))
picked <- read.csv(file.path(side.dir, "output", "datasets.csv"))
design <- design[design$dataset_id %in% picked$dataset_id, ]
model <- cmdstan_model(file.path(side.dir, "models", "linear_dates_response_gamma.stan"))

results <- mclapply(1:nrow(design), function(j)
{
	d <- design[j, ]

	# Values, true dates, phases and windows exactly as in the main study
	set.seed(d$seed)
	x <- runif(d$N, d$x_min, d$x_max)
	true.date <- rnorm(d$N, d$intercept + d$slope * x, d$sigma)
	sim <- simulate_overlap(d$N, 0, 0, 1, d$K, d$alpha_conc,
	                        overlap = d$overlap, assign_p = d$assign_p,
	                        true_date = true.date)

	# Full distribution: every grid year inside the window is equally likely
	grid <- seq(floor(min(sim$Start_date) / d$grid_step) * d$grid_step,
	            ceiling(max(sim$End_date) / d$grid_step) * d$grid_step, by = d$grid_step)
	year <- matrix(grid, nrow = d$N, ncol = length(grid), byrow = TRUE)
	log_p <- matrix(-Inf, nrow = d$N, ncol = length(grid))
	first <- rep(NA, d$N)
	last <- rep(NA, d$N)
	for (i in 1:d$N)
	{
		inside <- grid >= sim$Start_date[i] & grid <= sim$End_date[i]
		if (!any(inside)) inside[which.min(abs(grid - (sim$Start_date[i] + sim$End_date[i]) / 2))] <- TRUE
		log_p[i, inside] <- log(1 / sum(inside))
		first[i] <- min(which(inside))
		last[i] <- max(which(inside))
	}

	dat <- list(n = d$N, n_years = ncol(year), x = x, year = year,
	            log_p = log_p, first = first, last = last,
	            centre = (d$period_start + d$period_end) / 2, x_centre = (d$x_min + d$x_max) / 2,
	            half_cell = d$grid_step / 2)
	inits <- lapply(1:4, function(ch) list(a = runif(1, -0.5, 0.5), b = runif(1, -0.001, 0.001), s = runif(1, 0.5, 1.5)))
	fit <- model$sample(data = dat, chains = 4, parallel_chains = 1, init = inits,
	                    iter_warmup = 500, iter_sampling = 500, adapt_delta = 0.95,
	                    seed = d$seed, refresh = 0, show_messages = FALSE,
	                    show_exceptions = FALSE)
	posterior <- as.data.frame(fit$draws(c("intercept", "slope", "sigma"), format = "draws_df"))

	out <- data.frame(dataset_id = d$dataset_id)
	for (p in c("intercept", "slope", "sigma"))
	{
		q <- quantile(posterior[[p]], c(0.05, 0.25, 0.5, 0.75, 0.95))
		out[[paste0(p, "_med")]] <- q[3]
		out[[paste0(p, "_err")]] <- q[3] - d[[p]]
		out[[paste0(p, "_cov90")]] <- d[[p]] >= q[1] & d[[p]] <= q[5]
		out[[paste0(p, "_width90")]] <- q[5] - q[1]
	}
	out$n_divergent <- sum(fit$diagnostic_summary(quiet = TRUE)$num_divergent)
	out$max_rhat <- max(fit$summary(c("intercept", "slope", "sigma"))$rhat)
	out
}, mc.cores = n.workers)

failed <- !sapply(results, is.data.frame)
cat(sum(failed), "of", length(results), "fits failed\n")
results <- do.call(rbind, results[!failed])
write.csv(results, file.path(side.dir, "output", "gamma_results.csv"), row.names = FALSE)
