# ==============================================================================
# 11_ml_summary.R  -- machine-learning performance and permutation p-values (Table 2)
#   * performance = mean over the 5 seeds of the mean over the 4 held-out genotypes (R2, RMSE, MAE)
#   * permutation p = (1 + number of null R2 >= observed) / (B + 1); observed = seed-mean R2
#     (TabPFN-3.5: mean of 5 random states)
#   * gain = R2 of the better of elastic net and random forest (or of TabPFN-3.5) minus R2 of the soil history +
#     root size linear model
#   * the better of elastic net and random forest is chosen after fitting, so its p is also computed with the
#     selection repeated in each permutation (null = the larger of the two permuted R2), and Benjamini-Hochberg
#     q-values are computed across the seven responses
# Manuscript: Section 3.5; Table 2; Supplementary Methods S1.7
# Inputs : results/rds/ml_data.rds; results/ml/*.rds from 08-10, or the copies in datasets/ml_results
# Outputs: results/tables/ml_{performance_seed_mean, performance_per_genotype, permutation_pvalues,
#          summary_table, selection_adjusted_p}.csv
# ==============================================================================

ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
source(file.path(ROOT, "functions", "00_setup.R"))
RES <- ml_results_dir(); cat("ML scores read from", RES, "\n")

# ---- load ----
bs <- readRDS(file.path(RES, "benchmark_scores.rds"))
tp <- readRDS(file.path(RES, "tabpfn_scores.rds"))
sc <- rbind(bs, tp[, names(bs), with = FALSE])
rd_perm <- function(pat) { fl <- list.files(RES, pattern = pat, full.names = TRUE)
  if (length(fl)) rbindlist(lapply(fl, readRDS)) else NULL }
perm_tuned <- rd_perm("^perm_tuned_.*\\.rds$")
perm <- rbind(perm_tuned, rd_perm("^perm_tabpfn_.*\\.rds$"))
perm[learner == "regr.tabpfn", learner := "tabpfn"]
resps <- intersect(RESPONSES, unique(sc$response))

# ---- performance: mean over folds per seed, then mean/SD over seeds ----
per_seed <- sc[, .(rsq = mean(rsq), rmse = mean(rmse), mae = mean(mae)), by = .(set, learner, response, seed)]
perf <- per_seed[, .(rsq = mean(rsq), rsq_sd = sd(rsq), rmse = mean(rmse), mae = mean(mae)), by = .(set, learner, response)]
fold <- sc[, .(rsq = mean(rsq), rmse = mean(rmse), mae = mean(mae)), by = .(set, learner, response, genotype)]   # seed mean per genotype
R2 <- function(s, l, r) perf[set == s & learner == l & response == r, rsq]
RMSE <- function(s, l, r) perf[set == s & learner == l & response == r, rmse]

# ---- permutation p-values ----
obs <- rbind(perf[set == "full", .(response, learner, null = "full_free", obs = rsq)],
             perf[set == "full", .(response, learner, null = "full_strata", obs = rsq)],
             perf[set == "delta", .(response, learner, null = "delta_strata", obs = rsq)])
pv <- merge(perm, obs, by = c("response", "learner", "null"))[
  , .(B = .N, obs = obs[1], null_q95 = quantile(rsq, 0.95), p = (1 + sum(rsq >= obs[1])) / (.N + 1)),
  by = .(response, learner, null)]
P_ <- function(r, l, n) { x <- pv[response == r & learner == l & null == n, p]; if (length(x)) x else NA_real_ }

# ---- summary table (Table 2) ----
tab <- rbindlist(lapply(resps, function(r) {
  en <- R2("full", "glmnet", r); rf <- R2("full", "ranger", r)
  best <- if (en >= rf) "glmnet" else "ranger"
  best_delta <- if (R2("delta", "glmnet", r) >= R2("delta", "ranger", r)) "glmnet" else "ranger"
  data.table(response = r, featureless = R2("full", "featureless", r), factors_lm = R2("full", "factors_lm", r),
    glmnet = en, ranger = rf, tabpfn = R2("full", "tabpfn", r), best_interpretable = best,
    gain_best = max(en, rf) - R2("full", "factors_lm", r), gain_tabpfn = R2("full", "tabpfn", r) - R2("full", "factors_lm", r),
    rmse_factors_lm = RMSE("full", "factors_lm", r), rmse_best = RMSE("full", best, r), rmse_tabpfn = RMSE("full", "tabpfn", r),
    traits_best = max(R2("traits", "glmnet", r), R2("traits", "ranger", r)),
    delta_best = max(R2("delta", "glmnet", r), R2("delta", "ranger", r)), delta_tabpfn = R2("delta", "tabpfn", r),
    p_strata_best = P_(r, best, "full_strata"), p_strata_tabpfn = P_(r, "tabpfn", "full_strata"),
    p_free_best = P_(r, best, "full_free"), p_delta_best = P_(r, best_delta, "delta_strata"), delta_best_learner = best_delta,
    p_delta_tabpfn = P_(r, "tabpfn", "delta_strata"))
}))
tab[, `:=`(q_strata_best = p.adjust(p_strata_best, "BH"), q_strata_tabpfn = p.adjust(p_strata_tabpfn, "BH"))]
setorder(tab, -factors_lm)

# ---- best of elastic net / random forest: p with the selection repeated in each permutation ----
sel <- rbindlist(lapply(resps, function(r) {
  en <- R2("full", "glmnet", r); rf <- R2("full", "ranger", r); best <- if (en >= rf) "glmnet" else "ranger"; ob <- max(en, rf)
  w <- dcast(perm_tuned[null == "full_strata" & response == r], perm ~ learner, value.var = "rsq")
  own <- w[[best]]; mx <- pmax(w$glmnet, w$ranger)
  data.table(response = r, best, obs = ob, B = nrow(w), n_null_ge_obs_own = sum(own >= ob), p_own = (1 + sum(own >= ob)) / (nrow(w) + 1),
             n_null_ge_obs_max = sum(mx >= ob), p_selection = (1 + sum(mx >= ob)) / (nrow(w) + 1))
}))
sel[, `:=`(q_own = p.adjust(p_own, "BH"), q_selection = p.adjust(p_selection, "BH"))]

fwrite(perf, file.path(TAB_DIR, "ml_performance_seed_mean.csv")); fwrite(fold, file.path(TAB_DIR, "ml_performance_per_genotype.csv"))
fwrite(pv, file.path(TAB_DIR, "ml_permutation_pvalues.csv")); fwrite(tab, file.path(TAB_DIR, "ml_summary_table.csv"))
fwrite(sel, file.path(TAB_DIR, "ml_selection_adjusted_p.csv"))
print(tab[, .(response, factors_lm = round(factors_lm, 2), glmnet = round(glmnet, 2), ranger = round(ranger, 2), tabpfn = round(tabpfn, 2),
              gain_best = round(gain_best, 2), p_best = p_strata_best, gain_tabpfn = round(gain_tabpfn, 2), p_tabpfn = p_strata_tabpfn)])
print(sel, digits = 3)
