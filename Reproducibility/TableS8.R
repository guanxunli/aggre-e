# Check availability without loading the timed methods before the first run.
packages <- c("Rcpp", "RcppArmadillo", "qvalue", "IHW", "adaptMT")
for (pkg in packages) find.package(pkg)
source("ApplicationIII/time_test.R")
stopifnot(nrow(time_mat) == 100L, ncol(time_mat) == 5L)
times <- time_mat
colnames(times) <- c("BH", "IHW", "AdaPT", "SABHA", "eBH_FBC")
source("Reproducibility/helpers/timing_output.R")
write_timings(times, "ApplicationIII/results", "TableS8")
