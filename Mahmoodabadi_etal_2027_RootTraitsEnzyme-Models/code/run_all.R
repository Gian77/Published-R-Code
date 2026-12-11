# ==============================================================================
# run_all.R -- run the whole pipeline in order, from a clone of this directory.
#
#     Rscript code/run_all.R                 # everything except the machine-learning refits
#     RUN_ML=1 Rscript code/run_all.R        # also refit the machine-learning models (slow, needs TabPFN)
#
# Every script resolves its paths from the paper directory (this file's parent's
# parent), reads its inputs from datasets/ and results/, and writes to results/
# and figures/, so each one can also be run on its own after 01:
#
#     Rscript code/03_q2_robustness.R
#
# Without RUN_ML=1, 11 and 12 use the machine-learning scores shipped in
# datasets/ml_results (the 200-permutation tests take many CPU hours).
# ==============================================================================

ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
CODE_DIR <- file.path(ROOT, "code")
run_ml <- Sys.getenv("RUN_ML") == "1"

scripts <- c(
  # ---- data ----
  "01_prepare_data.R",       # 43 incubations, 22 root samples, 16-trait decorrelated set
  # ---- mixed models and multivariate analyses ----
  "02_trait_models.R",       # Q1-Q3 mixed models                       -> Figs 1-3, Tables S4, S5, S7
  "03_q2_robustness.R",      # robustness of the trait x soil effects  -> Table S6
  "04_pca.R",                # PCA of the root traits                  -> Fig. S3 data
  "05_residuals.R",          # residual diagnostics                    -> Fig. S2 data
  "06_rda.R",                # design-factor RDA                       -> Table S2
  "07_multiscale.R",         # multi-scale associations (exploratory)  -> Fig. 4 data
  # ---- machine learning (refits only with RUN_ML=1) ----
  if (run_ml) c("08_ml_benchmark.R",     # LOGO benchmark, elastic net / random forest
                "09_ml_tabpfn.R",        # TabPFN-3.5
                "10_ml_permutation.R"),  # permutation tests (set MODE=tuned and MODE=tabpfn; see the script)
  "11_ml_summary.R",         # Table 2 and permutation p-values
  # ---- figures (no new computation) ----
  "12_figures.R")            # Figs 1-5, S1-S4

for (s in file.path(CODE_DIR, scripts)) {
  message(sprintf("\n========== running %s ==========", basename(s)))
  t0 <- Sys.time()
  source(s, local = new.env())
  message(sprintf("---------- done %s (%.0fs) ----------", basename(s), as.numeric(Sys.time() - t0, units = "secs")))
}
message("\nALL DONE")
