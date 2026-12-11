# ==============================================================================
# 09_ml_tabpfn.R  -- TabPFN-3.5 on the same LOGO folds and feature sets as 08 (5 random states, untuned)
# TabPFN-3.5 = Python package tabpfn 9.2.0, ModelVersion V3_5 (checkpoint tabpfn-v3.5-20260909), called through
# reticulate (functions/learner_tabpfn.R); CPU. Needs RETICULATE_PYTHON (a Python with tabpfn 9.2.0) and the
# TabPFN licence token in TABPFN_TOKEN (or ~/.tabpfn_token).
# Manuscript: Section 3.5; Table 2; Fig. 5; Supplementary Methods S1.7
# Inputs : results/rds/ml_data.rds
# Outputs: results/ml/tabpfn_scores.rds
# Set TABPFN_WORKERS for parallel workers (default 12).
# ==============================================================================

ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
source(file.path(ROOT, "functions", "00_setup.R"))
source(file.path(ROOT, "functions", "ml_setup.R"))
suppressMessages(library(future))
setup_tabpfn()

mld <- load_ml(); d <- mld$data; f <- logo_sets(d)
seeds <- if (nzchar(Sys.getenv("SEEDS"))) as.integer(strsplit(Sys.getenv("SEEDS"), ",")[[1]]) else SEEDS
resps <- if (nzchar(Sys.getenv("RESPS"))) strsplit(Sys.getenv("RESPS"), ",")[[1]] else RESPONSES
sets <- list(full = list(identity, mld$features_full), traits = list(identity, mld$features_traits),
             delta = list(function(r) paste0("delta_", r), mld$features_delta))

warm <- LearnerRegrTabPFN$new()                       # download/load weights once before the workers start
warm$train(make_task(d, RESPONSES[1], mld$features_full, "warm"), row_ids = f$train[[1]])

lrns <- lapply(seeds, function(s) { l <- LearnerRegrTabPFN$new(); l$param_set$values$random_state <- s
                                    l$id <- paste0("tabpfn_s", s); l })
design <- rbindlist(lapply(names(sets), function(st) rbindlist(lapply(resps, function(r) {
  t <- make_task(d, sets[[st]][[1]](r), sets[[st]][[2]], paste(st, r, sep = "__"))
  rs <- rsmp("custom"); rs$instantiate(t, f$train, f$test)
  benchmark_grid(t, lrns, rs)
}))))
future::plan("multisession", workers = as.integer(Sys.getenv("TABPFN_WORKERS", "12")))
bmr <- benchmark(design, store_models = FALSE)
future::plan("sequential")
sc <- bmr$score(MEASURES)[, .(task_id, seed = as.integer(sub(".*_s", "", learner_id)), iteration,
                              rmse = regr.rmse, mae = regr.mae, rsq = regr.rsq)]
sc[, c("set", "response") := tstrsplit(task_id, "__", fixed = TRUE)][, task_id := NULL]
sc[, `:=`(learner = "tabpfn", genotype = f$levels[iteration])]
saveRDS(sc, file.path(ML_DIR, "tabpfn_scores.rds"))
print(sc[, .(rsq = round(mean(rsq), 3)), by = .(set, response)][order(set, response)])
