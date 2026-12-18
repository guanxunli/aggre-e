# S2 at mu = 2.2. Omit the extra Storey benchmark from the published comparison.
source("ApplicationII/test_time.R")
stopifnot(nrow(time_mat) == 500L, ncol(time_mat) == 6L)
times <- time_mat[, 1:5]
colnames(times) <- c("BH", "BC", "eBH_Ave", "eBH_Ada", "fast_eBH_Ada")
source("Reproducibility/helpers/timing_output.R")
write_timings(times, "ApplicationII/results", "TableS7")
