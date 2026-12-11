# Which kind of error does a calibrated date carry?
#
# A radiocarbon measurement has classical error, but a calibrated date is a
# posterior, and its summaries can behave either way. With error = summary - true:
#   classical: error unrelated to the true date, summaries MORE spread than truth
#   Berkson:   error unrelated to the summary, summaries LESS spread than truth
#
# The last two columns are the slope ratios a regression on that summary gives,
# with the date as the predictor (cov / var of the summary) and as the response
# (cov / var of the true date). No model is fitted: these are the expected
# values, to compare with the fitted slope ratios of the Case 1 recovery
# studies in both directions. 1000 dates per window, Case 1's own generator.
#
#   Rscript Simulations/time_as_predictor/Case1_Radiocarbon/scripts/diagnostics/10_calibrated_error_type.R

suppressMessages(library(rcarbon))
library(here)
source(here("Simulations", "shared", "dating", "case1_radiocarbon.R"))

windows <- list(steep = c(-1600, -1200), plateau = c(-800, -400))

for (window.name in names(windows)) {
  window <- windows[[window.name]]
  sim <- simulate_c14(1000, 8, 0.02, 2, window, 30, seed = 1)

  # Calibrate over the window plus 900 yr each side, which holds every date whole
  time.range <- sort(1950 - (window + c(-900, 900)), decreasing = TRUE)
  cal <- calibrate(sim$CRA, errors = sim$Error, calMatrix = TRUE,
                   timeRange = time.range, verbose = FALSE)
  # One column per date, one row per calendar year, each column summing to 1
  cal.prob  <- cal$calmatrix
  years     <- 1950 - as.numeric(rownames(cal.prob))
  cal.prob  <- sweep(cal.prob, 2, colSums(cal.prob), "/")
  in.window <- years >= window[1] & years <= window[2]

  # The last summary is the posterior mean under the right prior (the window),
  # which is what the model would give if it were told where the dates lie
  summaries <- list(
    # Midpoint of the 95% HPD range: the most probable years until they hold 95%
    "midpoint of 95% range" = apply(cal.prob, 2, function(p) {
      p <- p / sum(p); cut <- sort(p, decreasing = TRUE)[which(cumsum(sort(p, decreasing = TRUE)) >= 0.95)[1]]
      (min(years[p >= cut]) + max(years[p >= cut])) / 2 }),
    "calibrated median"     = apply(cal.prob, 2, function(p) years[which(cumsum(p) >= 0.5)[1]]),
    "calibrated mean"       = colSums(cal.prob * years),
    "mean, window prior"    = apply(cal.prob, 2, function(p) {
      kept <- p * in.window; sum(kept * years) / sum(kept) })
  )

  true.date <- sim$True_date
  cat("\n", window.name, "\n", sep = "")
  cat(sprintf("%-24s %8s %11s %10s %10s %10s\n", "summary", "sd ratio",
              "cor(e,true)", "cor(e,obs)", "as x", "as y"))
  for (s in names(summaries)) {
    summary.date <- summaries[[s]]
    error <- summary.date - true.date
    cat(sprintf("%-24s %8.2f %11.2f %10.2f %10.2f %10.2f\n", s,
                sd(summary.date) / sd(true.date), cor(error, true.date),
                cor(error, summary.date), cov(summary.date, true.date) / var(summary.date),
                cov(summary.date, true.date) / var(true.date)))
  }
}
