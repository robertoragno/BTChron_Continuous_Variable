# Picks the Case 3 time-as-response datasets for the sigma prior test:
# every dataset whose full-distribution fit collapsed (estimated sigma under
# half the true sigma), plus 100 that did not (50 with a real slope, 50 flat).
# Writes output/datasets.csv (dataset_id and whether it collapsed).
library(here)
case.dir <- here("Simulations", "time_as_response", "Case3_OverlappingPhases")
design <- read.csv(file.path(case.dir, "data", "design.csv"))
results <- read.csv(file.path(case.dir, "output", "recovery_results.csv"))
full <- results[results$model == "marginal", ]
d <- merge(full[, c("dataset_id", "sigma_med")], design)
d$collapsed <- d$sigma_med < 0.5 * d$sigma

set.seed(1)
others <- d[!d$collapsed, ]
keep.real <- sample(others$dataset_id[others$slope_condition == "random"], 50)
keep.zero <- sample(others$dataset_id[others$slope_condition == "zero"], 50)
picked <- d[d$collapsed | d$dataset_id %in% c(keep.real, keep.zero), c("dataset_id", "collapsed")]
write.csv(picked, here("Simulations", "esm", "sigma_prior", "output", "datasets.csv"), row.names = FALSE)
cat(nrow(picked), "datasets,", sum(picked$collapsed), "of them collapsed\n")
