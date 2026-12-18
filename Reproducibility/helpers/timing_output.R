# Preserve the unrounded per-replication elapsed times after the timed loop.
write_timings <- function(times, folder, table) {
  stopifnot(all(is.finite(times)), all(times >= 0))
  dir.create(folder, showWarnings = FALSE, recursive = TRUE)
  summary <- data.frame(method = colnames(times), mean_seconds = colMeans(times))
  write.csv(summary, file.path(folder, paste0(table, ".csv")), row.names = FALSE)
  write.csv(data.frame(replication = seq_len(nrow(times)), times),
            file.path(folder, paste0(table, "_times.csv")), row.names = FALSE)
  print(summary, row.names = FALSE, digits = 8)
}
