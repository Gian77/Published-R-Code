# ==============================================================================
# 10_ml_permutation.R  -- label-permutation tests of the LOGO R2 (200 permutations)
# In each outer LOGO fold the TRAINING responses are permuted, the learner is refitted (elastic net re-tuned with
# grouped inner folds) and R2 is computed on the unchanged held-out responses; mean over the 4 folds. Three nulls:
#   full_free   : all predictors, free permutation                              -> any signal?
#   full_strata : all predictors, permuted within soil history x root size      -> root traits beyond soil history and root size?
#   delta_strata: control-referenced responses (traits + root size), within root size
# MODE=tuned  -> elastic net + random forest;  MODE=tabpfn -> TabPFN-3.5 (random_state 0; see 09 for the requirements)
# Each permutation has its own fixed seed, so the permutations can be split into chunks (CHUNK, PERMS_PER_TASK; e.g.
# one SLURM array task per chunk) and give the same result. The shipped results used 20 chunks of 10 per mode.
# Manuscript: Section 3.5; Table 2; Fig. 5 (asterisks); Fig. S4; Supplementary Methods S1.7
# Inputs : results/rds/ml_data.rds
# Outputs: results/ml/perm_<mode>_<from>_<to>.rds
# Runtime: about 2-3 h per chunk of 10 permutations and mode on 4-12 cores.
# ==============================================================================

ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
source(file.path(ROOT, "functions", "00_setup.R"))
source(file.path(ROOT, "functions", "ml_setup.R"))
suppressMessages({ library(mlr3extralearners); library(future) })
mode <- Sys.getenv("MODE", "tuned")
if (mode == "tabpfn") setup_tabpfn()
mld <- load_ml(); d <- mld$data; f <- logo_sets(d)
per_task <- as.integer(Sys.getenv("PERMS_PER_TASK", as.character(B_PERM)))
aid   <- as.integer(Sys.getenv("CHUNK", Sys.getenv("SLURM_ARRAY_TASK_ID", "1")))
perms <- ((aid - 1) * per_task + 1):(aid * per_task)
resps <- if (nzchar(Sys.getenv("RESPS"))) strsplit(Sys.getenv("RESPS"), ",")[[1]] else RESPONSES

nulls <- list(
  full_free    = list(target = identity, feats = mld$features_full, strata = NULL),
  full_strata  = list(target = identity, feats = mld$features_full, strata = interaction(d$system, d$rootsize, drop = TRUE)),
  delta_strata = list(target = function(r) paste0("delta_", r), feats = mld$features_delta, strata = droplevels(d$rootsize)))
permute <- function(y, idx, strata) {
  if (is.null(strata)) return(y[sample.int(length(y))])
  s <- strata[idx]; out <- y
  for (lv in unique(s)) { k <- which(s == lv); out[k] <- y[k][sample.int(length(k))] }
  out
}
learners <- if (mode == "tabpfn") {
  warm <- LearnerRegrTabPFN$new()
  warm$train(make_task(d, RESPONSES[1], mld$features_full, "warm"), row_ids = f$train[[1]])
  { l <- LearnerRegrTabPFN$new(); l$id <- "tabpfn"; list(tabpfn = l) }
} else list(glmnet = lrn_glmnet(), ranger = lrn_ranger(1))

rows <- list()
for (ri in seq_along(resps)) for (ni in seq_along(nulls)) for (b in perms) {
  nl <- nulls[[ni]]; tcol <- nl$target(resps[ri])
  set.seed(1e6 * ni + 1e4 * ri + b)
  for (k in seq_along(f$train)) {
    tr <- f$train[[k]]; te <- f$test[[k]]
    dd <- copy(d); dd[[tcol]][tr] <- permute(d[[tcol]][tr], tr, nl$strata)
    t <- make_task(dd, tcol, nl$feats, sprintf("%s|%s|%d|%d", resps[ri], names(nulls)[ni], b, k))
    rs <- rsmp("custom"); rs$instantiate(t, list(tr), list(te))
    rows[[length(rows) + 1]] <- benchmark_grid(t, unname(learners), rs)
  }
}
design <- rbindlist(rows)
cat("Resample experiments:", nrow(design), "\n")
workers <- as.integer(Sys.getenv(if (mode == "tabpfn") "TABPFN_WORKERS" else "NCORES",
                                 if (mode == "tabpfn") "12" else "4"))
future::plan("multisession", workers = workers)
bmr <- benchmark(design, store_models = FALSE)
future::plan("sequential")
sc <- bmr$score(msr("regr.rsq"))[, .(task_id, learner = sub("\\.tuned$", "", learner_id), rsq = regr.rsq)]
sc[, c("response", "null", "perm", "fold") := tstrsplit(task_id, "|", fixed = TRUE)]
sc <- sc[, .(rsq = mean(rsq)), by = .(response, null, learner, perm = as.integer(perm))]
out <- file.path(ML_DIR, sprintf("perm_%s_%03d_%03d.rds", mode, min(perms), max(perms)))
saveRDS(sc, out); cat("Saved", nrow(sc), "rows to", out, "\n")
