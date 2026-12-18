# S1 and S2, followed by the four panels of Figure 1.
source("Reproducibility/helpers/replication.R")
check_packages(plot_packages)
if (!plot_only()) {
  check_packages(worker_packages)
  run_script("ApplicationII/bhbc.R")
  run_script("ApplicationII/bcbh.R")
}
run_script("ApplicationII/plot_res.R")
