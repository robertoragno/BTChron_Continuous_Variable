# Point estimate against true date for four dating situations, drawn with each
# case's own generator. Classical error shows as vertical scatter around the
# 1:1 line (estimates more spread than the true dates); Berkson error shows as
# horizontal bands (the true dates spread around a shared estimate). Each panel
# gives the SD of the estimates over the SD of the true dates, and the slope
# ratio a regression on the estimates would give with time as predictor
# (cov / var of the estimate) and as response (cov / var of the true date).
# Writes figures/point_estimates.png.
library(here)
suppressMessages(library(rcarbon))
library(ggplot2)

source(here("Simulations", "shared", "dating", "case1_radiocarbon.R"))
source(here("Simulations", "shared", "dating", "case2_independent_ranges.R"))
source(here("Simulations", "shared", "dating", "case3_overlapping_phases.R"))

n <- 400
panels <- c("Case 1, steep section: calibrated median",
            "Case 1, plateau: midpoint of the 95% range",
            "Case 2: midpoint of the date range",
            "Case 3: midpoint of the phase")
points <- data.frame()

# Case 1: calibrate once per window, then take the median (steep section) or the
# midpoint of the 95% HPD range (plateau), as in the recovery study
windows <- list(steep = c(-1600, -1200), plateau = c(-800, -400))
for (w in names(windows))
{
	win <- windows[[w]]
	sim <- simulate_c14(n, 8, 0.02, 2, win, 30, seed = 1)
	cal <- calibrate(sim$CRA, errors = sim$Error, calMatrix = TRUE, verbose = FALSE,
	                 timeRange = sort(1950 - (win + c(-900, 900)), decreasing = TRUE))
	years <- 1950 - as.numeric(rownames(cal$calmatrix))
	m <- sweep(cal$calmatrix, 2, colSums(cal$calmatrix), "/")
	estimate <- rep(NA, n)
	for (i in 1:n)
	{
		p <- m[, i]
		if (w == "steep") estimate[i] <- years[which(cumsum(p) >= 0.5)[1]]
		if (w == "plateau")
		{
			cut <- sort(p, decreasing = TRUE)[which(cumsum(sort(p, decreasing = TRUE)) >= 0.95)[1]]
			estimate[i] <- (min(years[p >= cut]) + max(years[p >= cut])) / 2
		}
	}
	panel <- ifelse(w == "steep", panels[1], panels[2])
	points <- rbind(points, data.frame(panel = panel, true = sim$True_date, estimate = estimate))
}

# Case 2: core setting, half of the ranges coarse
sim <- simulate_ranges(n, 8, 0.02, 2, seed = 1)
points <- rbind(points, data.frame(panel = panels[3], true = sim$True_date,
                                   estimate = (sim$Start_date + sim$End_date) / 2))

# Case 3: core setting, six phases
sim <- simulate_overlap(n, 8, 0.02, 2, K = 6, alpha_conc = 1, overlap = 0.5, assign_p = 0.2, seed = 1)
points <- rbind(points, data.frame(panel = panels[4], true = sim$True_date,
                                   estimate = (sim$Start_date + sim$End_date) / 2))
points$panel <- factor(points$panel, levels = panels)

# Spread and expected slope ratios for each panel
labels <- data.frame()
for (p in panels)
{
	d <- points[points$panel == p, ]
	sd.ratio <- sd(d$estimate) / sd(d$true)
	as.x <- cov(d$estimate, d$true) / var(d$estimate)
	as.y <- cov(d$estimate, d$true) / var(d$true)
	labels <- rbind(labels, data.frame(panel = p, x = min(d$true), y = max(d$estimate),
	                                   text = sprintf("SD ratio %.2f\nslope ratio: %.2f as predictor, %.2f as response",
	                                                  sd.ratio, as.x, as.y)))
	cat(p, "| SD ratio", round(sd.ratio, 2), "| as predictor", round(as.x, 2),
	    "| as response", round(as.y, 2), "\n")
}
labels$panel <- factor(labels$panel, levels = panels)

year.labels <- function(x) ifelse(x < 0, paste(abs(x), "BCE"), paste(x, "CE"))

p <- ggplot(points, aes(true, estimate)) +
	geom_abline(aes(intercept = 0, slope = 1, linetype = "1:1 line"), colour = "grey50") +
	geom_point(aes(colour = "simulated record"), size = 0.9, alpha = 0.6) +
	geom_text(data = labels, aes(x, y, label = text), hjust = 0, vjust = 1, size = 3,
	          colour = "grey20", lineheight = 0.95) +
	scale_colour_manual(values = c("simulated record" = "#780000")) +
	scale_linetype_manual(values = c("1:1 line" = "dashed")) +
	scale_x_continuous(labels = year.labels) +
	scale_y_continuous(labels = year.labels) +
	facet_wrap(~ panel, scales = "free", ncol = 2) +
	labs(x = "true date", y = "point estimate", colour = NULL, linetype = NULL) +
	theme_classic(base_size = 11) +
	theme(legend.position = "bottom", strip.background = element_blank(),
	      strip.text = element_text(size = 10.5, face = "bold", hjust = 0),
	      panel.border = element_rect(fill = NA, colour = "grey30"))

ggsave(here("Simulations", "shared", "figures", "point_estimates.png"), p, width = 10, height = 9,
       dpi = 300, bg = "white")
