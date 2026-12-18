# Full-sample rejection counts and split-sample Jaccard indices.
source("Reproducibility/helpers/replication.R")
check_inputs(file.path("ApplicationI/datasets/cdi_schubert_results", c(
  "cdi_schubert.metadata.txt", "RDP/cdi_schubert.otu_table.100.denovo.rdp_assigned"
)))
check_packages(c(cpp_packages, "MicrobiomeStat"))
run_script("ApplicationI/realdatas/cdi_schubert.R")
run_script("ApplicationI/realdatas/cdi_schubert_permu.r")
