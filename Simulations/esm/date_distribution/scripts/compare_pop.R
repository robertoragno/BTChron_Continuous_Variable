# Flat dates against the estimated normal distribution of the dates, on the
# same datasets: slope ratio, 90% coverage, interval width, sigma bias.
library(here)
design <- read.csv(here("Simulations", "time_as_predictor", "Case1_Radiocarbon", "data", "design.csv"))
old <- read.csv(here("Simulations", "time_as_predictor", "Case1_Radiocarbon", "output", "recovery_results.csv"))
new <- read.csv(here("Simulations", "esm", "date_distribution", "output", "pop_results.csv"))

old <- old[old$model == "marginal" & old$dataset_id %in% new$dataset_id, ]
both <- merge(rbind(old[, intersect(names(old), names(new))],
                    new[, intersect(names(old), names(new))]), design)

for (w in c("plateau", "steep")) for (m in c("marginal", "marginal_pop")) {
	s <- both[both$window == w & both$model == m, ]
	cat(sprintf("%-8s %-13s ratio %.3f  cov90 %.2f  width %.5f  sigma bias %+.2f  n %d\n",
	            w, m, coef(lm(slope_med ~ slope, data = s))[2], mean(s$slope_cov90),
	            mean(s$slope_width90), mean(s$sigma_med - s$sigma), nrow(s)))
}
if ("tau_t_med" %in% names(new)) {
	n2 <- merge(new, design)
	cat("\ntau_t posterior median (true spread of a uniform 400 yr window is 115 yr):\n")
	print(round(tapply(n2$tau_t_med, n2$window, median), 1))
	cat("divergences:", sum(new$n_divergent), " max R-hat:", round(max(new$max_rhat), 3), "\n")
}
