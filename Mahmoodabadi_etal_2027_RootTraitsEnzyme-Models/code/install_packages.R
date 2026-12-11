# Install the R packages used by the pipeline (CRAN). Run once: Rscript code/install_packages.R
# The results in the paper were produced with R 4.5.2 and the versions listed in README.md.
# TabPFN-3.5 (scripts 09 and 10 only) additionally needs Python with tabpfn 9.2.0 (see README.md).

options(repos = c(CRAN = "https://cloud.r-project.org"))
pkgs <- c("data.table", "lme4", "pbkrtest", "nlme", "vegan", "permute", "caret",
          "ggplot2", "patchwork", "ggrepel", "ggdendro",
          "mlr3", "mlr3learners", "mlr3pipelines", "mlr3tuning", "paradox", "glmnet", "ranger",
          "future", "R6", "reticulate", "lgr", "remotes")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
# mlr3extralearners is not on CRAN
if (!requireNamespace("mlr3extralearners", quietly = TRUE)) remotes::install_github("mlr-org/mlr3extralearners", upgrade = "never")
for (p in c(pkgs, "mlr3extralearners")) message(sprintf("%-18s %s", p, requireNamespace(p, quietly = TRUE)))
