# Classical and Berkson error in the date, time as predictor. The same true
# trend is fitted twice: once on dates that scatter around the true dates
# (classical), once on phase midpoints, around which the true dates scatter
# (Berkson). Each record is drawn at the date used in the regression, with a
# grey line back to its true date. Writes figures/error_types.png.
library(here)
library(ggplot2)

set.seed(12)
n <- 60
true.intercept <- 2
true.slope <- 0.01
period <- c(0, 800)

true.date <- runif(n, period[1], period[2])
value <- true.intercept + true.slope * true.date + rnorm(n, 0, 0.6)

# Classical: each record gets its own estimate, scattered around its true date
classical.date <- true.date + rnorm(n, 0, 150)

# Berkson: four phases of 200 years, each record gets the midpoint of its phase
bounds <- seq(period[1], period[2], by = 200)
phase <- findInterval(true.date, bounds, rightmost.closed = TRUE)
berkson.date <- (bounds[phase] + bounds[phase + 1]) / 2

types <- c("Classical error: each date scatters around the true date",
           "Berkson error: true dates scatter around a shared date")
points <- data.frame(type = factor(rep(types, each = n), levels = types),
                     true.date = rep(true.date, 2),
                     used.date = c(classical.date, berkson.date),
                     value = rep(value, 2))

# Fitted lines on the dates used in the regression
fit.classical <- coef(lm(value ~ classical.date))
fit.berkson <- coef(lm(value ~ berkson.date))
lines <- data.frame(type = factor(rep(types, each = 2), levels = types),
                    line = rep(c("true trend", "fitted trend"), 2),
                    intercept = c(true.intercept, fit.classical[1], true.intercept, fit.berkson[1]),
                    slope = c(true.slope, fit.classical[2], true.slope, fit.berkson[2]))
lines$line <- factor(lines$line, levels = c("true trend", "fitted trend"))
cat("fitted slope ratio: classical", round(fit.classical[2] / true.slope, 2),
    "Berkson", round(fit.berkson[2] / true.slope, 2), "\n")

p <- ggplot(points) +
	geom_segment(aes(x = true.date, xend = used.date, y = value, yend = value),
	             colour = "grey80", linewidth = 0.3) +
	geom_point(aes(true.date, value, shape = "true date"), colour = "grey60", size = 1.6) +
	geom_point(aes(used.date, value, shape = "date used in the regression"), colour = "black", size = 1.8) +
	geom_abline(data = lines, aes(intercept = intercept, slope = slope, colour = line,
	                              linetype = line), linewidth = 0.8) +
	scale_shape_manual(values = c("true date" = 1, "date used in the regression" = 16),
	                   breaks = c("true date", "date used in the regression")) +
	scale_colour_manual(values = c("true trend" = "grey40", "fitted trend" = "#780000")) +
	scale_linetype_manual(values = c("true trend" = "dashed", "fitted trend" = "solid")) +
	facet_wrap(~ type, ncol = 2) +
	labs(x = "date (years)", y = "measured value", shape = NULL, colour = NULL, linetype = NULL) +
	theme_classic(base_size = 11) +
	theme(legend.position = "bottom", strip.background = element_blank(),
	      strip.text = element_text(size = 10.5, face = "bold", hjust = 0))

ggsave(here("Simulations", "shared", "figures", "error_types.png"), p, width = 10, height = 4.8,
       dpi = 300, bg = "white")
