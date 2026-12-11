# ==============================================================================
# ml_setup.R  -- mlr3 task builder, leave-one-genotype-out folds and learners
# Sourced by the machine-learning scripts (code/08-10) after 00_setup.R.
#   * outer leave-one-genotype-out (LOGO) cross-validation: genotype defines the folds, never a feature
#   * scaling inside the pipeline (fitted on the training data only)
#   * elastic net lightly tuned with genotype-grouped inner folds; random forest with fixed settings;
#     TabPFN-3.5 untuned (functions/learner_tabpfn.R)
#   * references: featureless (training mean) and an additive soil history + root size linear model
# ==============================================================================

suppressPackageStartupMessages({
  library(mlr3); library(mlr3learners); library(mlr3pipelines); library(mlr3tuning); library(paradox)
})
lgr::get_logger("mlr3")$set_threshold("warn")
lgr::get_logger("bbotk")$set_threshold("warn")

SEEDS   <- 1:5
N_EVALS <- as.integer(Sys.getenv("N_EVALS", "30"))     # elastic-net random-search budget
B_PERM  <- as.integer(Sys.getenv("B_PERM", "200"))     # permutations per test

load_ml <- function() readRDS(file.path(RDS_DIR, "ml_data.rds"))   # written by 01_prepare_data.R

# ---- task builder: genotype is the GROUP column (used by grouped inner CV), never a feature ----
make_task <- function(dat, target_col, features, id) {
  df <- as.data.frame(dat[, c(features, "genotype", target_col), with = FALSE])
  names(df)[ncol(df)] <- "y"
  t <- as_task_regr(df, target = "y", id = id)
  t$col_roles$feature <- features
  t$col_roles$group <- "genotype"
  t
}
logo_sets <- function(dat) {
  g <- droplevels(factor(dat$genotype)); lv <- levels(g)
  list(levels = lv, train = lapply(lv, function(x) which(g != x)), test = lapply(lv, function(x) which(g == x)))
}

# ---- learners ----
lrn_featureless <- function() { l <- lrn("regr.featureless"); l$id <- "featureless"; l }
lrn_factors <- function() {
  l <- as_learner(po("select", selector = selector_name(c("system", "rootsize"))) %>>%
                  po("encode", method = "treatment") %>>% lrn("regr.lm"))
  l$id <- "factors_lm"; l
}
lrn_glmnet <- function(n_evals = N_EVALS) {
  base <- as_learner(po("scale") %>>% po("encode", method = "treatment") %>>% lrn("regr.glmnet"))
  at <- auto_tuner(
    tuner = tnr("random_search"), learner = base,
    resampling = rsmp("cv", folds = 3),            # task has a group role -> genotype-grouped inner folds
    measure = msr("regr.rmse"),
    search_space = ps(regr.glmnet.alpha = p_dbl(0, 1),
                      regr.glmnet.s     = p_dbl(1e-3, 10, logscale = TRUE)),
    terminator = trm("evals", n_evals = n_evals), store_models = FALSE)
  at$id <- "glmnet"; at
}
lrn_ranger <- function(seed = 1L) {
  l <- lrn("regr.ranger", num.trees = 1000L, min.node.size = 5L, mtry.ratio = 1 / 3, seed = as.integer(seed))
  l$id <- "ranger"; l
}
MEASURES <- msrs(c("regr.rmse", "regr.mae", "regr.rsq"))
LRN_LAB <- c(featureless = "Featureless", factors_lm = "Soil history + root size (LM)", glmnet = "Elastic net",
             ranger = "Random forest", tabpfn = "TabPFN-3.5")

# ---- TabPFN-3.5 through reticulate: the Python interpreter and the licence token come from the environment ----
setup_tabpfn <- function() {
  source(file.path(PROJ_DIR, "functions", "learner_tabpfn.R"), local = globalenv())
  if (!nzchar(Sys.getenv("RETICULATE_PYTHON")))
    stop("Set RETICULATE_PYTHON to a Python with tabpfn 9.2.0 installed (see README).")
  if (!nzchar(Sys.getenv("TABPFN_TOKEN")) && file.exists(path.expand("~/.tabpfn_token")))
    Sys.setenv(TABPFN_TOKEN = trimws(readLines(path.expand("~/.tabpfn_token"), warn = FALSE)[1]))
  Sys.setenv(OMP_NUM_THREADS = "2", MKL_NUM_THREADS = "2")
  invisible(TRUE)
}
