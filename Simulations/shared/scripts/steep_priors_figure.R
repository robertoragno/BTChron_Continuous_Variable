# Slope ratio and coverage of the full-distribution model under three priors for
# the true dates, Case 1 with time as predictor, laboratory-error sweep.
# Replaces the table of the same numbers in the ESM.
#   flat      uniform over the whole calendar, as in the main results
#   window    each date restricted to the study window (diagnostics/window_prior.csv)
#   flexible  distribution of the dates estimated from the data, 40 fixed bumps
#             (archived period model, commit 5ee9fb4)
# Writes figures/steep_priors.png.
library(here)
library(ggplot2)

case.dir <- here("Simulations", "time_as_predictor", "Case1_Radiocarbon")
design <- read.csv(file.path(case.dir, "data", "design.csv"))
sweep <- design[design$sweep == "factor" & design$slope_condition == "random", ]

flat <- read.csv(file.path(case.dir, "output", "recovery_results.csv"))
flat <- flat[flat$model == "marginal" & flat$dataset_id %in% sweep$dataset_id, ]
window <- read.csv(file.path(case.dir, "output", "diagnostics", "window_prior.csv"))
flex <- read.csv(here("Simulations", "archive", "period_model", "output", "period_full",
                      "recovery_results.csv"))
flex <- flex[flex$model == "period" & flex$sweep == "factor" & flex$slope_condition == "random",
             c("dataset_id", "slope_med", "slope_cov90")]

# Slope ratio and coverage per window and laboratory error
summarise <- function(res, prior)
{
	m <- merge(res[, c("dataset_id", "slope_med", "slope_cov90")],
	           sweep[, c("dataset_id", "slope", "window", "lab_error")], by = "dataset_id")
	out <- data.frame()
	for (w in c("plateau", "steep")) for (e in c(15, 30, 50))
	{
		s <- m[m$window == w & m$lab_error == e, ]
		# Bars as in 04_recovery_plots.R: the lm confidence interval for the
		# slope ratio, a Jeffreys interval for coverage. Both are the sampling
		# error of the 100 datasets behind each point
		calib <- lm(slope_med ~ slope, data = s)
		k <- sum(s$slope_cov90)
		n <- nrow(s)
		out <- rbind(out, data.frame(prior = prior,
			setting = paste0(ifelse(w == "plateau", "Plateau", "Steep"), ", ", e),
			ratio = coef(calib)[2], ratio.lo = confint(calib)[2, 1], ratio.hi = confint(calib)[2, 2],
			coverage = k / n, cov.lo = qbeta(0.025, k + 0.5, n - k + 0.5),
			cov.hi = qbeta(0.975, k + 0.5, n - k + 0.5)))
	}
	out
}
x <- rbind(summarise(flat, "Flat"), summarise(window, "Window"), summarise(flex, "Flexible"))
x$prior <- factor(x$prior, levels = c("Flat", "Window", "Flexible"))
x$setting <- factor(x$setting, levels = rev(c("Plateau, 15", "Plateau, 30", "Plateau, 50",
                                              "Steep, 15", "Steep, 30", "Steep, 50")))
print(x, row.names = FALSE, digits = 3)

# One panel per metric, with the value each one is aiming at
long <- rbind(data.frame(x[, c("prior", "setting")], metric = "Slope ratio",
                         value = x$ratio, lo = x$ratio.lo, hi = x$ratio.hi),
              data.frame(x[, c("prior", "setting")], metric = "Coverage of the 90% interval",
                         value = x$coverage, lo = x$cov.lo, hi = x$cov.hi))
long$metric <- factor(long$metric, levels = c("Slope ratio", "Coverage of the 90% interval"))
target <- data.frame(metric = factor(c("Slope ratio", "Coverage of the 90% interval"),
                                     levels = levels(long$metric)), value = c(1, 0.9))

p <- ggplot(long, aes(x = value, y = setting, colour = prior)) +
	geom_vline(data = target, aes(xintercept = value, linetype = "Target"), colour = "grey60") +
	geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.35, position = position_dodge(width = 0.6)) +
	scale_colour_manual(values = c("Flat" = "grey60", "Window" = "grey25", "Flexible" = "#780000")) +
	scale_linetype_manual(values = c("Target" = "dotted")) +
	facet_wrap(~ metric, scales = "free_x") +
	labs(title = "Recovery of the slope under three priors for the true dates",
	     x = NULL, y = NULL, colour = NULL, linetype = NULL) +
	theme_classic(base_size = 11) +
	theme(plot.title = element_text(size = 12, face = "bold"),
	      legend.position = "bottom", strip.background = element_blank(),
	      panel.spacing.x = unit(1.5, "lines"),
	      panel.grid.major.y = element_line(colour = "grey92"))
ggsave(here("Simulations", "shared", "figures", "steep_priors.png"), p,
       width = 10, height = 4, dpi = 300)
