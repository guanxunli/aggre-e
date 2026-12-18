set.seed(1)
# Load required libraries
library(Rcpp)
library(RcppArmadillo)
sourceCpp("ApplicationI/utilities.cpp")
library(MicrobiomeStat)
alpha <- 0.2
result_dir <- "ApplicationI/results/cdi_vs_h"
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
otu_file <- "ApplicationI/datasets/cdi_schubert_results/RDP/cdi_schubert.otu_table.100.denovo.rdp_assigned"
meta_file <- "ApplicationI/datasets/cdi_schubert_results/cdi_schubert.metadata.txt"

# Extract count matrix (features x samples)
otu <- read.delim(otu_file, header=TRUE, sep="\t", row.names=1, comment.char="", stringsAsFactors=FALSE)
meta <- read.table(meta_file, sep="\t")
colnames(meta) <- meta[1, ]
meta <- meta[-1, ]
index_col <- which(colnames(otu) %in% meta$sample_id == TRUE)
otu <- otu[, index_col]
index_row <- which(meta$sample_id %in% colnames(otu) == TRUE)
meta <- meta[index_row, ]
idx <- match(colnames(otu), meta$sample_id)
meta <- meta[idx, ]

# Restrict the matched cohort before applying the OTU prevalence filter.
keep <- meta$DiseaseState %in% c("CDI", "H")
otu <- otu[, keep, drop = FALSE]
meta <- meta[keep, , drop = FALSE]
stopifnot(identical(colnames(otu), meta$sample_id), !anyDuplicated(meta$sample_id),
          all(c("CDI", "H") %in% meta$DiseaseState))
print(table(meta$DiseaseState))

# Parse taxonomic information from OTU identifiers to get phylum for each OTU
tax_split <- strsplit(rownames(otu), ";")
phylum_vec <- sapply(tax_split, function(x) {                      # extract the phylum component
  phylum_field <- x[2]  # second field is p__<PhylumName>
  sub("^p__*", "", phylum_field)  # remove "p__" prefix to get phylum name
})
phylum_use <- c("Bacteroidetes", "Firmicutes", "Proteobacteria")
n_group <- length(phylum_use)
taxa_use <- which(phylum_vec %in% phylum_use)
phylum_vector <- phylum_vec[taxa_use]
otu_counts <- otu[taxa_use, ]
# filtering
index_use <- which(apply(otu_counts, 1, function(x) {
  sum(x != 0)
}) >= 10)
otu_counts <- otu_counts[index_use, ]
ntaxon <- nrow(otu_counts)
nsample <- ncol(otu_counts)
phylum_vector <- phylum_vector[index_use]

## run linda
formula <- "~u"
n_splits <- 100L
method_names <- c("BC_Com", "eBH_Ada")
out_list <- lapply(seq_along(method_names), function(i) matrix(NA_real_, n_splits, n_group))
split_details <- vector("list", n_splits)

Y <- otu_counts
rownames(Y) <- paste0("taxa", 1:ntaxon)
colnames(Y) <- paste0("sample", 1:nsample)

cond_vec <- as.factor(ifelse(meta$DiseaseState == "CDI", 1, 0))
cond_vec1 <- which(cond_vec == 1)
n1 <- length(cond_vec1)
cond_vec0 <- which(cond_vec == 0)
n0 <- length(cond_vec0)

# Each OTU belongs to exactly one phylum, so we can count set overlaps by phylum.
compare_sets <- function(a, b, method, iter) {
  counts <- function(idx) tabulate(match(phylum_vector[idx], phylum_use), nbins = n_group)
  n_inter <- counts(intersect(a, b))
  n_union <- counts(union(a, b))
  data.frame(split = iter, method = method, phylum = phylum_use,
             half1 = counts(a), half2 = counts(b), intersection = n_inter, union = n_union,
             jaccard = ifelse(n_union == 0L, NA_real_, n_inter / n_union))
}

for (iter in seq_len(n_splits)) {
  print(iter)
  
  idx1 <- sample(seq_len(n1), size = floor(n1 / 2))
  idx0 <- sample(seq_len(n0), size = floor(n0 / 2))
  idx <- c(cond_vec1[idx1], cond_vec0[idx0])
  Y1 <- Y[, idx]
  Y2 <- Y[, -idx]
  
  Z1 <- cond_vec[idx]
  Z1 <- as.data.frame(Z1)
  colnames(Z1) <- "u"
  
  Z2 <- cond_vec[-idx]
  Z2 <- as.data.frame(Z2)
  colnames(Z2) <- "u"
  
  options(warn = -1)
  res1 <- linda(feature.dat = Y1, meta.dat = Z1, formula = formula)
  pval_vec1 <- res1$output$u1$pvalue
  res2 <- linda(feature.dat = Y2, meta.dat = Z2, formula = formula)
  pval_vec2 <- res2$output$u1$pvalue
  options(warn = 0)
  stopifnot(identical(rownames(res1$output$u1), rownames(Y1)),
            identical(rownames(res2$output$u1), rownames(Y2)))
  
  #### run BC method
  ## joint BC
  res_joint1 <- bc_fun_cpp(p_value = pval_vec1, alpha = alpha)
  index_joint1 <- res_joint1$index_select + 1L
  res_joint2 <- bc_fun_cpp(p_value = pval_vec2, alpha = alpha)
  index_joint2 <- res_joint2$index_select + 1L
  
  ## adaptive eBH
  pvalue_list <- split(pval_vec1, phylum_vector)
  index_list <- split(seq_len(ntaxon), phylum_vector)
  res_weight <- ebh_apa_cpp(
    pvalue_list = pvalue_list, alpha_bc = alpha,
    alpha_ebh = alpha
  )
  index_tmp <- res_weight$index_select + 1L
  index_weight1 <- unlist(index_list)[index_tmp]
  
  pvalue_list <- split(pval_vec2, phylum_vector)
  index_list <- split(seq_len(ntaxon), phylum_vector)
  res_weight <- ebh_apa_cpp(
    pvalue_list = pvalue_list, alpha_bc = alpha,
    alpha_ebh = alpha
  )
  index_tmp <- res_weight$index_select + 1L
  index_weight2 <- unlist(index_list)[index_tmp]
  
  joint <- compare_sets(index_joint1, index_joint2, method_names[1], iter)
  adaptive <- compare_sets(index_weight1, index_weight2, method_names[2], iter)
  out_list[[1]][iter, ] <- joint$jaccard
  out_list[[2]][iter, ] <- adaptive$jaccard
  split_details[[iter]] <- rbind(joint, adaptive)
}
split_details <- do.call(rbind, split_details)
saveRDS(out_list, file.path(result_dir, "cdi_schubert_reproducibility.rds"))
write.csv(split_details, file.path(result_dir, "jaccard_splits.csv"), row.names = FALSE)
jaccard_summary <- do.call(rbind, lapply(seq_along(out_list), function(i) {
  x <- out_list[[i]]
  both_empty <- colSums(is.na(x))
  d <- split_details[split_details$method == method_names[i], ]
  single_empty <- xor(d$half1 == 0L, d$half2 == 0L)
  mean_jaccard <- colMeans(x, na.rm = TRUE)
  mean_jaccard[both_empty == nrow(x)] <- NA_real_
  data.frame(method = method_names[i], phylum = phylum_use, both_empty = both_empty,
             single_empty = tabulate(match(d$phylum[single_empty], phylum_use), nbins = n_group),
             valid_splits = nrow(x) - both_empty, mean_jaccard = mean_jaccard)
}))
write.csv(jaccard_summary, file.path(result_dir, "jaccard_summary.csv"), row.names = FALSE)
print(transform(jaccard_summary, mean_jaccard = round(mean_jaccard, 4)))
