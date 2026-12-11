# Coverage of the 90% interval against dataset size, one panel per case and
# scenario, read from each case's output/recovery_metrics.csv (core datasets
# with a random slope, 100 per size). Writes figures/coverage_by_n.png.
#
# Shows that coverage falls as datasets grow wherever the slope is slightly
# biased: the bias stays the same while the intervals narrow.
library(here)
library(ggplot2)

directions <- c("time_as_predictor" = "Time as predictor", "time_as_response" = "Time as response")
cases <- c("Case1_Radiocarbon", "Case2_IndependentRanges", "Case3_OverlappingPhases", "Case4_MergedPhases")
case.names <- c("Case 1, plateau", "Case 2", "Case 3", "Case 4")

x <- data.frame()
for (d in names(directions))
{
	for (i in 1:length(cases))
	{
		m <- read.csv(here("Simulations", d, cases[i], "output", "recovery_metrics.csv"))
		m <- m[m$figure == "checks/recovery_by_n" & m$metric == "90% coverage", ]
		m$case <- case.names[i]
		m$direction <- directions[d]
		x <- rbind(x, m)
	}
}
x$direction <- factor(x$direction, levels = directions)
x$N <- as.numeric(sub("N = ", "", x$level))
x$model[x$model == "Midpoint / Median"] <- "Midpoint"
x$model <- factor(x$model, levels = c("Midpoint", "Calibrated median", "Full distribution"))
print(x[order(x$direction, x$case, x$model, x$N), c("direction", "case", "model", "N", "value", "lo", "hi")], row.names = FALSE)

p <- ggplot(x, aes(x = N, y = value, colour = model)) +
	geom_hline(aes(yintercept = 0.9, linetype = "Target"), colour = "grey60") +
	geom_line() +
	geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.3) +
	scale_colour_manual(values = c("Midpoint" = "grey60", "Calibrated median" = "grey25",
	                               "Full distribution" = "#780000")) +
	scale_linetype_manual(values = c("Target" = "dotted")) +
	# Dataset sizes double, so a log scale spaces them evenly
	scale_x_log10(breaks = c(50, 100, 200, 500)) +
	# Time as response reaches 0.01, so the axis covers the whole range
	scale_y_continuous(limits = c(0, 1)) +
	facet_grid(direction ~ case) +
	labs(title = "Coverage against dataset size",
	     x = "Records per dataset", y = "Coverage of the 90% interval",
	     colour = NULL, linetype = NULL) +
	theme_classic(base_size = 11) +
	theme(plot.title = element_text(size = 12, face = "bold"),
	      legend.position = "bottom", strip.background = element_blank(),
	      panel.spacing = unit(1, "lines"),
	      panel.grid.major.y = element_line(colour = "grey90"))
ggsave(here("Simulations", "shared", "figures", "coverage_by_n.png"), p,
       width = 10, height = 6, dpi = 300)
