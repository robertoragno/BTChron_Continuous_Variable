# Why the true dates are not spread evenly inside a phase (Case 3, ESM).
#
# Two panels sharing one calendar axis. The top repeats the phase scheme of the
# Case 3 figure in the paper, with one phase picked out and the strips it shares
# with its neighbours shaded. The bottom shows where the true date of a find
# labelled with that phase actually falls, against the flat window the
# full-distribution model uses. The steps line up with the shared strips above.
#
# The phase scheme is the legible one of the paper figure (K = 6, alpha = 1,
# seed 35); the probability of being assigned to the earlier phase is 0.2, the
# reference setting of the recovery study.
library(here)
library(ggplot2)
library(patchwork)

source(here("Simulations", "shared", "dating", "case3_overlapping_phases.R"))

K <- 6; ALPHA <- 1; PHASE_SEED <- 35
OVERLAP <- 0.5
ASSIGN_P <- 0.2
SHOWN <- 5          # the phase drawn in full: long, with a neighbour on each side
ACCENT <- "#780000"

# Probability that a find with true date t gets each phase label, for every
# whole year of the period. Follows the assignment rule in simulate_overlap();
# copied from time_as_predictor/Case3_OverlappingPhases/scripts/checks/01_check_window_shape.R
label_probability <- function(bounds, overlap, assign_p, period_start, period_end)
{
	K <- length(bounds) - 1
	t <- period_start:period_end
	phase <- findInterval(t, bounds, rightmost.closed = TRUE, all.inside = TRUE)
	reach <- overlap * diff(bounds) / 2
	win_lo <- round(bounds[-(K + 1)] - reach)
	win_hi <- round(bounds[-1] + reach)
	prob <- matrix(0, nrow = length(t), ncol = K)
	prob[cbind(seq_along(t), phase)] <- 1
	if (overlap > 0)
	{
		in_prev <- phase > 1 & t <= win_hi[pmax(phase - 1, 1)]
		in_next <- phase < K & t >= win_lo[pmin(phase + 1, K)]
		only_prev <- which(in_prev & !in_next)
		only_next <- which(in_next & !in_prev)
		prob[cbind(only_prev, phase[only_prev])] <- 1 - assign_p
		prob[cbind(only_prev, phase[only_prev] - 1)] <- assign_p
		prob[cbind(only_next, phase[only_next])] <- assign_p
		prob[cbind(only_next, phase[only_next] + 1)] <- 1 - assign_p
	}
	list(year = t, prob = prob, win_lo = win_lo, win_hi = win_hi)
}

sim <- simulate_overlap(20, 8, 0.02, 2, K, ALPHA, overlap = OVERLAP,
                        assign_p = ASSIGN_P, seed = PHASE_SEED)
bounds <- attr(sim, "bounds")
period <- c(100, 900)
lp <- label_probability(bounds, OVERLAP, ASSIGN_P, period[1], period[2])

reach <- OVERLAP * diff(bounds) / 2
phases <- data.frame(phase = 1:K, lo = bounds[-(K + 1)] - reach, hi = bounds[-1] + reach,
                     mid = (bounds[-(K + 1)] + bounds[-1]) / 2)

# The two strips the chosen phase shares with its neighbours
# The years this phase shares with a neighbour: those it does not keep outright
share <- lp$prob[, SHOWN]
strips <- data.frame(
	xmin = c(min(lp$year[share == 1 - ASSIGN_P]), min(lp$year[share == ASSIGN_P])),
	xmax = c(max(lp$year[share == 1 - ASSIGN_P]), max(lp$year[share == ASSIGN_P])),
	label = c("shared with the earlier neighbour", "shared with the later neighbour"))
strips$mid <- (strips$xmin + strips$xmax) / 2

# Only the chosen phase and its two neighbours, so no bar is cut off
near <- phases[phases$phase %in% (SHOWN - 1):(SHOWN + 1), ]
zoom <- c(min(near$lo), max(near$hi)) + c(-1, 1) * 0.03 * (max(near$hi) - min(near$lo))

top <- ggplot(near) +
	geom_rect(data = strips, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
	          fill = ACCENT, alpha = 0.12) +
	geom_rect(aes(xmin = lo, xmax = hi, ymin = K - phase, ymax = K - phase + 0.8,
	              fill = phase == SHOWN), colour = "grey30", linewidth = 0.3) +
	geom_text(aes(x = mid, y = K - phase + 0.4, label = paste0("P", phase)), size = 3.2) +
	scale_fill_manual(values = c(`TRUE` = "grey70", `FALSE` = "grey90"), guide = "none") +
	labs(x = NULL, y = NULL) +
	theme_classic(base_size = 11) +
	theme(axis.text = element_blank(), axis.ticks = element_blank(),
	      axis.line = element_blank(), plot.margin = margin(5, 5, 0, 5))

# Where a find labelled with the chosen phase really falls. The window can run
# past the end of the study period, where no date was ever deposited, so the
# years are extended to cover it: the true distribution is zero out there, the
# flat window is not
years <- min(lp$win_lo[SHOWN], period[1]):max(lp$win_hi[SHOWN], period[2])
p <- rep(0, length(years))
inside <- match(lp$year, years, nomatch = 0)
p[inside] <- lp$prob[inside > 0, SHOWN] / sum(lp$prob[, SHOWN])
flat <- years >= lp$win_lo[SHOWN] & years <= lp$win_hi[SHOWN]
shape <- rbind(
	data.frame(year = years, density = p, line = "True distribution"),
	data.frame(year = years, density = ifelse(flat, 1 / sum(flat), NA),
	           line = "Flat window used by the model"))

bottom <- ggplot(shape, aes(year, density, colour = line)) +
	geom_rect(data = strips, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf,
	                             fill = "Years shared with a neighbouring phase"),
	          alpha = 0.12, inherit.aes = FALSE) +
	geom_step(linewidth = 0.7, na.rm = TRUE) +
	scale_fill_manual(values = c("Years shared with a neighbouring phase" = ACCENT)) +
	scale_colour_manual(values = c("True distribution" = ACCENT,
	                               "Flat window used by the model" = "grey50")) +
	scale_x_continuous(breaks = c(1, 250, 500, 750, 1000),
	                   labels = c("1 CE", "250 CE", "500 CE", "750 CE", "1000 CE")) +
	labs(x = "calendar year", y = "probability per year", colour = NULL, fill = NULL) +
	theme_classic(base_size = 11) +
	theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "pt"),
	      plot.margin = margin(0, 5, 5, 5))

fig <- (top + coord_cartesian(xlim = zoom, ylim = c(K - SHOWN - 1.2, K - SHOWN + 2))) /
	(bottom + coord_cartesian(xlim = zoom)) +
	plot_layout(heights = c(1.6, 3)) +
	plot_annotation(title = "True dates against the flat window",
	                theme = theme_classic(base_size = 11) +
	                        theme(plot.title = element_text(size = 12, face = "bold")))
ggsave(here("Simulations", "shared", "figures", "case3_shape.png"), fig,
       width = 9, height = 5.6, dpi = 300, bg = "white")
cat("wrote case3_shape.png\n")
