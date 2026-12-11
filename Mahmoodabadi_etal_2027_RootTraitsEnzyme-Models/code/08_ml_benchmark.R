# ==============================================================================
# 08_ml_benchmark.R  -- leave-one-genotype-out (LOGO) benchmark: 3 feature sets x 5 seeds
#   full   : 16 traits + soil history + root size  -> featureless, soil history + root size LM, elastic net, random forest
#   traits : 16 traits only                        -> featureless, elastic net, random forest
#   delta  : control-referenced responses (response minus the no-root controls of the same soil x root-size
#            experiment); 16 traits + root size     -> featureless, LM (uses soil history), elastic net, random forest
# Elastic net: random search (30 configurations) with genotype-grouped inner folds; random forest: fixed settings.
# Performance per held-out genotype: RMSE, MAE and R2 = 1 - sum((y - yhat)^2) / sum((y - mean of the held-out genotype)^2).
# TabPFN-3.5 on the same folds: 09_ml_tabpfn.R.
# Manuscript: Section 3.5; Table 2; Fig. 5; Supplementary Methods S1.7
# Inputs : results/rds/ml_data.rds
# Outputs: results/ml/benchmark_scores.rds (per held-out genotype and seed)
# Set NCORES for parallel workers (future multisession). Runtime: ~1 h on 4 cores.
# ==============================================================================

ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
source(file.path(ROOT, "functions", "00_setup.R"))
source(file.path(ROOT, "functions", "ml_setup.R"))
suppressMessages({ library(mlr3extralearners); library(future) })

mld <- load_ml(); d <- mld$data
seeds <- if (nzchar(Sys.getenv("SEEDS"))) as.integer(strsplit(Sys.getenv("SEEDS"), ",")[[1]]) else SEEDS
resps <- if (nzchar(Sys.getenv("RESPS"))) strsplit(Sys.getenv("RESPS"), ",")[[1]] else RESPONSES
f <- logo_sets(d)

grid_for <- function(set, target_fun, feats, learners) {
  rbindlist(lapply(resps, function(r) {
    t <- make_task(d, target_fun(r), feats, paste(set, r, sep = "__"))
    rs <- rsmp("custom"); rs$instantiate(t, f$train, f$test)
    benchmark_grid(t, learners, rs)
  }))
}
# the delta LM needs 'system' as a feature; the other delta learners must not see it
lrn_drop_system <- function(l) {
  g <- as_learner(po("select", selector = selector_invert(selector_name("system"))) %>>% l)
  g$id <- l$id; g
}

workers <- as.integer(Sys.getenv("NCORES", "4"))
future::plan("multisession", workers = workers)
all_scores <- list()
for (s in seeds) {
  set.seed(s)
  design <- rbind(
    grid_for("full",   identity, mld$features_full,
             list(lrn_featureless(), lrn_factors(), lrn_glmnet(), lrn_ranger(s))),
    grid_for("traits", identity, mld$features_traits,
             list(lrn_featureless(), lrn_glmnet(), lrn_ranger(s))),
    grid_for("delta",  function(r) paste0("delta_", r), c(mld$features_delta, "system"),
             list(lrn_featureless(), lrn_factors(), lrn_drop_system(lrn_glmnet()), lrn_drop_system(lrn_ranger(s)))))
  bmr <- benchmark(design, store_models = FALSE)
  sc <- bmr$score(MEASURES)[, .(task_id, learner = sub("\\.tuned$", "", learner_id), iteration,
                                rmse = regr.rmse, mae = regr.mae, rsq = regr.rsq)]
  sc[, c("set", "response") := tstrsplit(task_id, "__", fixed = TRUE)][, task_id := NULL]
  sc[, `:=`(seed = s, genotype = f$levels[iteration])]
  all_scores[[length(all_scores) + 1]] <- sc
  cat("seed", s, "done:", nrow(sc), "rows\n")
}
future::plan("sequential")
scores <- rbindlist(all_scores)
out <- file.path(ML_DIR, "benchmark_scores.rds")
saveRDS(scores, out)
print(scores[, .(rsq = round(mean(rsq), 3)), by = .(set, learner, response)][order(set, response, learner)])
