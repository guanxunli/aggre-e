# MWAS, Pasilla and Hammer. Check all inputs before starting the analyses.
source("Reproducibility/helpers/replication.R")
check_packages(c(plot_packages, "patchwork"))
folder <- "ApplicationIII/realdata"
if (!plot_only()) {
  check_inputs(file.path(folder, "datasets", c(
    "MWAS/amgut.meta.dat.rds", "MWAS/amgut.otu.dat.rds",
    "MWAS/amgut.otu.name.rds", "hammer_eset.RData"
  )))
  check_packages(c(covariate_packages, "DESeq2", "Biobase", "dplyr", "pasilla"))
  for (script in c("mwas.R", "pasilla.r", "hammer.R")) {
    run_script(file.path(folder, script))
  }
}
check_inputs(file.path("ApplicationIII/results/realdata", c("mwas_res.rds", "pasilla_res.rds", "hammer_res.rds")))
run_script(file.path(folder, "plot_res.R"))
