# Prior check: the same datasets fitted with the paper's priors and with priors
# ten times wider. Prints one row per case, model and prior.
library(here)

out <- data.frame()
for (case in c("Case1_Radiocarbon", "Case2_IndependentRanges"))
{
	wide <- read.csv(here("Simulations", "esm", "prior_check", "output", paste0(case, "_wide.csv")))
	paper <- read.csv(here("Simulations", "time_as_predictor", case, "output", "recovery_results.csv"))
	paper <- merge(paper, wide[, c("dataset_id", "model")])
	both <- rbind(data.frame(paper, prior = "paper"), data.frame(wide, prior = "wide"))
	both$slope_true <- both$slope_med - both$slope_err
	for (m in unique(both$model))
	{
		for (p in c("paper", "wide"))
		{
			s <- both[both$model == m & both$prior == p, ]
			out <- rbind(out, data.frame(case = case, model = m, prior = p, n = nrow(s),
			                             slope_ratio = round(coef(lm(slope_med ~ slope_true, data = s))[2], 3),
			                             coverage90 = round(mean(s$slope_cov90), 3),
			                             sigma_bias = round(mean(s$sigma_err), 3),
			                             width90 = signif(mean(s$slope_width90), 3),
			                             max_rhat = round(max(s$max_rhat), 3)))
		}
		# Paired: how far the slope estimate moved, as a share of its 90% interval
		a <- both[both$model == m & both$prior == "paper", ]
		b <- both[both$model == m & both$prior == "wide", ]
		b <- b[match(a$dataset_id, b$dataset_id), ]
		cat(case, m, "median shift in slope / interval width:",
		    round(median(abs(a$slope_med - b$slope_med) / a$slope_width90), 3), "\n")
	}
}
rownames(out) <- NULL
print(out)
