# One simulation script generates Tables 2, S3, S4 and S5 in that order.
source("Reproducibility/helpers/replication.R")
check_packages(worker_packages)
run_script("ApplicationI/simu_code.R")

# Each method's columns alternate power and FDP, overall and then by group.
# The extra Bonferroni-adjusted BC row in the four-group runs is not in the paper.
summarize_setting <- function(id) {
  x <- readRDS(sprintf("ApplicationI/results/setting%d.rds", id))
  groups <- if (id <= 2L) 2L else 4L
  methods <- c("BC_Com", "BC_Sep", if (groups == 4L) "BC_sn", "eBH_1", "eBH_2", "eBH_Ada")
  width <- 2L * (groups + 1L)
  stopifnot(nrow(x) == 1000L, ncol(x) == width * length(methods))
  averages <- matrix(colMeans(x), ncol = width, byrow = TRUE)
  colnames(averages) <- c("Power", "FDR", paste0(c("Power_", "FDR_"), rep(seq_len(groups), each = 2L)))
  result <- data.frame(setting = c("E1", "E2", "F1", "F2", "F3")[id],
                       method = methods, averages)
  result[methods != "BC_sn", ]
}

write.csv(rbind(summarize_setting(1), summarize_setting(2)),
          "ApplicationI/results/Table2.csv", row.names = FALSE)
for (id in 3:5) {
  write.csv(summarize_setting(id), sprintf("ApplicationI/results/TableS%d.csv", id),
            row.names = FALSE)
}
