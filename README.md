# Assembling and aggregating false discovery rate procedures through leave-one-out compound e-values

Replication code for the paper by Guanxun Li and Xianyang Zhang. The numbered figure and table scripts are in [Reproducibility/](Reproducibility/). The shared R functions and data source list are in [Reproducibility/helpers/](Reproducibility/helpers/). The scripts load these files automatically.

Run the commands below from the **repository root**, the directory containing this README and `ApplicationI/`. Each entry point calls the original analysis scripts in order. There is no need to compile the C++ files separately.

## 1. Set up R

We used **R 4.5.2** and **Bioconductor 3.22**. A working R build toolchain with a C++ compiler is required for `Rcpp::sourceCpp()`. The parallel simulations start 10 local workers by default. Install the packages once in R. The separate command for `adaptMT` uses the [CRAN archive](https://cran.r-project.org/src/contrib/Archive/adaptMT/).

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages(c(
  "BiocManager", "Rcpp", "RcppArmadillo", "foreach", "doParallel", "doRNG",
  "ggplot2", "gridExtra", "patchwork", "scales", "dplyr", "MicrobiomeStat"
))
install.packages("https://cran.r-project.org/src/contrib/Archive/adaptMT/adaptMT_1.0.0.tar.gz",
                 repos = NULL, type = "source")
BiocManager::install(c("IHW", "qvalue", "DESeq2", "Biobase", "pasilla"),
                     version = "3.22", ask = FALSE, update = FALSE)
```

<details>
<summary>Package versions in the reference environment</summary>

The installation commands use the available repository versions. The versions below identify our local environment.

| Purpose | Versions |
|---|---|
| Compilation and parallel runs | Rcpp 1.1.1, RcppArmadillo 15.2.3-1, foreach 1.5.2, doParallel 1.0.17, doRNG 1.8.6.3, parallel 4.5.2 (included in R) |
| Multiple testing and microbiome analysis | IHW 1.38.0, qvalue 2.42.0, adaptMT 1.0.0, MicrobiomeStat 1.4 |
| RNA sequencing data | DESeq2 1.50.2, Biobase 2.70.0, pasilla 1.38.0, dplyr 1.2.0 |
| Graphics | ggplot2 4.0.2, gridExtra 2.3, patchwork 1.3.2, scales 1.4.0 |
| Installation | BiocManager 1.30.27 |

</details>

## 2. Obtain the data

Only **Table S6** and **Figure S5** require external data. The simulations and timing experiments generate their own inputs. Run this command once to download the six external files and verify their SHA-256 checksums.

```sh
Rscript --vanilla download_data.R
```

The downloader keeps existing files and stops on a checksum mismatch. For manual setup, [the input manifest](Reproducibility/helpers/data-sources.csv) lists each direct download URL, destination and checksum. Use the original filenames and preserve capitalization.

| Data | Source and files | Destination |
|---|---|---|
| CDI | [MicrobiomeHD](https://doi.org/10.5281/zenodo.840333), using the [archived copy in MOSAIC](https://github.com/tommyfuu/MOSAIC/tree/5230b2b88b3fdd823e77522b843685f53fda80db/data/cdi_3_microbiomeHD/cdi_schubert_results). Keep `cdi_schubert.metadata.txt` and `RDP/cdi_schubert.otu_table.100.denovo.rdp_assigned`. | `ApplicationI/datasets/cdi_schubert_results/` |
| Pasilla | The [pasilla package](https://bioconductor.org/packages/pasilla/) supplies `pasilla_gene_counts.tsv` and `pasilla_sample_annotation.csv`. | The script locates both files in the package's `extdata/` directory. |
| Hammer | [ReCount, hammer_eset.RData](https://bowtie-bio.sourceforge.net/recount/ExpressionSets/hammer_eset.RData) | `ApplicationIII/realdata/datasets/` |
| MWAS | [American Gut Project](https://doi.org/10.6084/m9.figshare.6137198), using the [processed CAMT files](https://github.com/jchen1981/CAMT/tree/976f33fc1972e65da153a7f3125e3ccc6aff5afe/RealData/Data/MWAS). Keep `amgut.meta.dat.rds`, `amgut.otu.dat.rds` and `amgut.otu.name.rds`. | `ApplicationIII/realdata/datasets/MWAS/` |

## 3. Run the analyses

Run any one entry point independently. To generate all empirical tables and figures, run the following commands once each. **A full run replaces the corresponding local outputs.** The simulation grids can take a long time. Run the two timing experiments separately on an otherwise idle machine.

```sh
Rscript --vanilla Reproducibility/Table2.R     # Also produces Tables S3, S4 and S5
Rscript --vanilla Reproducibility/Figure1.R
Rscript --vanilla Reproducibility/Figure2.R    # Also produces Figures S1 and S4
Rscript --vanilla Reproducibility/FigureS2.R
Rscript --vanilla Reproducibility/FigureS3.R
Rscript --vanilla Reproducibility/TableS6.R
Rscript --vanilla Reproducibility/FigureS5.R
Rscript --vanilla Reproducibility/TableS7.R
Rscript --vanilla Reproducibility/TableS8.R
```