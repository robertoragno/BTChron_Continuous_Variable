# Overview of the recovery studies: slope ratio, slope coverage, precision (the
# 90% interval width over the true slope) and relative bias in sigma for every
# case and both directions. The first three are read from each case's
# output/recovery_metrics.csv. The relative bias in sigma (posterior median
# minus true sigma, over true sigma) is computed here from recovery_results.csv,
# on the same datasets, so that predictor (value units) and response (years) can
# share an axis. The Case 1 steep section is not in the core design: its row uses
# the 300 datasets of the lab error sweep. Writes figures/overview.png.
library(here)
library(ggplot2)

cases <- c("Case1_Radiocarbon", "Case2_IndependentRanges", "Case3_OverlappingPhases", "Case4_MergedPhases")
model.names <- c(midpoint = "Midpoint", median = "Calibrated median", marginal = "Full distribution")
x <- data.frame()
for (direction in c("time_as_predictor", "time_as_response"))
{
	for (case in cases)
	{
		case.dir <- here("Simulations", direction, case)
		m <- read.csv(file.path(case.dir, "output", "recovery_metrics.csv"))
		# Headline rows only; the not-converged rows of time as response are left out
		m <- m[(m$figure == "recovery_summary" & m$level %in% c("Hallstatt plateau", "all", "converged")) |
		       (m$figure == "recovery_by_window" & m$level == "Steep section"), ]
		m <- m[m$metric %in% c("Slope ratio", "90% coverage", "Relative interval width"),
		       c("level", "model", "metric", "n", "value", "lo", "hi")]

		# Relative bias in sigma on the same datasets
		design <- read.csv(file.path(case.dir, "data", "design.csv"))
		results <- read.csv(file.path(case.dir, "output", "recovery_results.csv"))
		r <- merge(results, design[, c("dataset_id", "sweep", "rep", "slope_condition", "sigma",
		                               intersect("window", names(design)))])
		r <- r[r$slope_condition == "random", ]
		r$sigma_rel <- r$sigma_err / r$sigma
		# Time as response: only datasets whose full-distribution fit converged
		full <- r[r$model == "marginal", ]
		r <- r[r$dataset_id %in% full$dataset_id[full$max_rhat < 1.05], ]
		core <- r[r$sweep == "core" & r$rep <= 100, ]
		groups <- list(core)
		levels <- c(ifelse(case == "Case1_Radiocarbon", "Hallstatt plateau",
		                   ifelse(direction == "time_as_response", "converged", "all")))
		if (case == "Case1_Radiocarbon")
		{
			groups[[2]] <- r[r$sweep == "factor" & r$window == "steep", ]
			levels[2] <- "Steep section"
		}
		for (g in 1:length(groups))
		{
			for (model in unique(groups[[g]]$model))
			{
				s <- groups[[g]][groups[[g]]$model == model, ]
				se <- sd(s$sigma_rel) / sqrt(nrow(s))
				name <- model.names[model]
				if (case != "Case1_Radiocarbon" & model == "midpoint") name <- "Midpoint / Median"
				m <- rbind(m, data.frame(level = levels[g], model = name, metric = "Relative bias in σ",
				                         n = nrow(s), value = mean(s$sigma_rel),
				                         lo = mean(s$sigma_rel) - 2 * se, hi = mean(s$sigma_rel) + 2 * se))
			}
		}

		m$case <- paste("Case", substr(case, 5, 5))
		m$case[m$level == "Hallstatt plateau"] <- "Case 1, plateau"
		m$case[m$level == "Steep section"] <- "Case 1, steep"
		m$direction <- gsub("_", " ", direction)
		x <- rbind(x, m)
	}
}

# The relative bias in sigma must use as many datasets as the other metrics
print(aggregate(n ~ direction + case + metric, data = x, FUN = function(v) paste(unique(v), collapse = "/")))

x$model[x$model == "Midpoint / Median"] <- "Midpoint"
x$model <- factor(x$model, levels = c("Midpoint", "Calibrated median", "Full distribution"))
x$metric[x$metric == "90% coverage"] <- "Coverage (90%)"
x$metric[x$metric == "Relative interval width"] <- "Precision"
x$metric <- factor(x$metric, levels = c("Slope ratio", "Coverage (90%)", "Precision", "Relative bias in σ"))
x$case <- factor(x$case, levels = rev(c("Case 1, plateau", "Case 1, steep", "Case 2", "Case 3", "Case 4")))
targets <- data.frame(metric = factor(c("Slope ratio", "Coverage (90%)", "Relative bias in σ"),
                                     levels = levels(x$metric)),
                      target = c(1, 0.9, 0))

p <- ggplot(x, aes(x = value, y = case, colour = model)) +
	geom_vline(data = targets, aes(xintercept = target, linetype = "Target"), colour = "grey60") +
	geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y",
	              position = position_dodge(width = 0.6)) +
	geom_point(size = 2, position = position_dodge(width = 0.6)) +
	scale_colour_manual(values = c("Midpoint" = "grey60", "Calibrated median" = "grey25",
	                               "Full distribution" = "#780000")) +
	scale_linetype_manual(values = c("Target" = "dotted")) +
	facet_grid(direction ~ metric, scales = "free_x") +
	# The error bars are explained in the caption of the paper figure
	labs(title = "Recovery of the slope and of the residual error", x = NULL, y = NULL, colour = NULL, linetype = NULL) +
	theme_classic(base_size = 11) +
	theme(plot.title = element_text(size = 12, face = "bold"),
	      legend.position = "bottom", strip.background = element_blank(),
	      panel.spacing.x = unit(1.5, "lines"))
ggsave(here("Simulations", "shared", "figures", "overview.png"), p, width = 13, height = 6.5, dpi = 300)
