# Optional. Fetch the public inputs for Table S6 and Figure S5 without replacing files.
inputs <- read.csv("Reproducibility/helpers/data-sources.csv", colClasses = "character")

fetch_input <- function(path, url, sha256) {
  if (file.exists(path)) {
    if (tools::sha256sum(path) != sha256) {
      stop("Unexpected checksum. Kept the existing file: ", path, call. = FALSE)
    }
    message("Verified ", path)
    return(invisible(NULL))
  }

  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(tmp))
  message("Downloading ", path)
  if (download.file(url, tmp, mode = "wb", quiet = TRUE) != 0L ||
      tools::sha256sum(tmp) != sha256) {
    stop("Download or checksum failed for ", path, call. = FALSE)
  }
  if (!file.copy(tmp, path, overwrite = FALSE)) {
    stop("Could not save ", path, call. = FALSE)
  }
}

options(timeout = max(300, getOption("timeout")))
for (i in seq_len(nrow(inputs))) {
  fetch_input(inputs$path[i], inputs$url[i], inputs$sha256[i])
}
