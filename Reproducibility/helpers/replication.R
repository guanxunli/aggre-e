# Helpers for the numbered entry points. Run from the repository root.
cpp_packages <- c("Rcpp", "RcppArmadillo")
worker_packages <- c(cpp_packages, "foreach", "doParallel", "doRNG")
covariate_packages <- c(cpp_packages, "qvalue", "IHW", "adaptMT")
plot_packages <- c("ggplot2", "gridExtra")

check_packages <- function(packages) {
  # Check before fitting. Some method scripts catch errors and report no rejections.
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Missing or unloadable packages: ", paste(missing, collapse = ", "),
         ". See the installation instructions in README.md.", call. = FALSE)
  }
}

check_inputs <- function(paths) {
  missing <- paths[!file.exists(paths)]
  if (length(missing)) {
    stop("See README.md for the following missing inputs:\n",
         paste(missing, collapse = "\n"), call. = FALSE)
  }
}

# Each original script gets its own global environment, RNG state and Rcpp library.
run_script <- function(path) {
  message("Running ", path)
  status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(path)))
  if (status != 0L) stop("Failed to run ", path, call. = FALSE)
}

plot_only <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args)) return(FALSE)
  if (!identical(args, "--plot-only")) stop("Expected --plot-only or no arguments.")
  TRUE
}

run_covariate_figures <- function(folder) {
  check_packages(c(plot_packages, "scales"))
  if (!plot_only()) {
    check_packages(union(worker_packages, covariate_packages))
    run_script(file.path(folder, "simu_code.R"))
  }
  run_script(file.path(folder, "plot_res.R"))
}
