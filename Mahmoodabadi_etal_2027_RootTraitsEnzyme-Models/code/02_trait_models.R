# ==============================================================================
# 02_trait_models.R  -- one-trait-at-a-time linear mixed models for Q1-Q3
# For each response (7) x trait (22; z-scored over the 43 incubations), REML fits with lme4:
#   Q1  y ~ trait + system*rootsize + (1 | root_sample)                 test: trait            (Kenward-Roger F)
#   Q2  y ~ trait*system + system*rootsize + (1 | root_sample)          test: trait:system
#   Q3  y ~ trait*rootsize + system*rootsize + (1 | root_sample)        test: trait:rootsize
#   S1  y ~ trait + genotype + system*rootsize + (1 | root_sample)      Q1 within genotypes (sensitivity)
# The soil history x root-size cell means make every slope a within-soil, within-size effect. Slopes are per
# 1 SD of the trait, in response units (slope_sd: per SD of the response). Kenward-Roger tests and adjusted
# covariance (pbkrtest). Benjamini-Hochberg FDR within each question over the 7 x 16 = 112 tests of the main
# (decorrelated) trait set (column q); q_all22 = BH over all 7 x 22 tests (sensitivity analysis with all traits).
# Residual checks of the Q1 models: Shapiro-Wilk, Bartlett across the four soil x root-size groups, and the
# slope of a fixed-effects-only model.
# Manuscript: Sections 3.1-3.3; Figs 1-3; Tables S4a-c, S5, S7
# Inputs : results/rds/data.rds
# Outputs: results/tables/{q1_trait_effects, q1_sensitivity_genotype, q2_soil_interaction, q3_size_interaction,
#          trait_range_by_size, model_checks}.csv; results/rds/models.rds
# ==============================================================================

ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
source(file.path(ROOT, "functions", "00_setup.R"))
suppressMessages({ library(lme4); library(pbkrtest) })

d <- load_data()$data
stopifnot(d[, uniqueN(mlg), by = root_sample][, all(V1 == 1)])     # MLG is a root-sample property

kr_test <- function(big, small) { k <- KRmodcomp(big, small)$test["Ftest", ]; c(F = k$stat, ndf = k$ndf, ddf = k$ddf, p = k$p.value) }
kr_lin  <- function(m, L) {                       # estimate, KR SE, KR ddf and p for a linear combination L'b
  b <- fixef(m); V <- as.matrix(vcovAdj(m))
  est <- sum(L * b); se <- sqrt(drop(t(L) %*% V %*% L))
  k <- KRmodcomp(m, matrix(L, nrow = 1))$test["Ftest", ]
  c(est = est, se = se, ddf = k$ddf, p = k$p.value)
}
ci <- function(x) c(lo = x[["est"]] - qt(0.975, x[["ddf"]]) * x[["se"]], hi = x[["est"]] + qt(0.975, x[["ddf"]]) * x[["se"]])
fit <- function(f, dat) suppressMessages(lmer(f, data = dat, REML = TRUE))

lv_sys <- levels(d$system); lv_size <- levels(d$rootsize)
q1 <- q2 <- q3 <- s1 <- chk <- list()
for (r in RESPONSES) {
  sd_y <- sd(d[[r]])
  for (tr in TRAITS) {
    dd <- data.table(y = d[[r]], dy = d[[paste0("delta_", r)]], z = as.numeric(scale(d[[tr]])),
                     system = d$system, rootsize = d$rootsize, genotype = d$genotype, root_sample = d$root_sample)
    m0 <- fit(y ~ system * rootsize + (1 | root_sample), dd)
    m1 <- fit(y ~ z + system * rootsize + (1 | root_sample), dd)
    m2 <- fit(y ~ z * system + system * rootsize + (1 | root_sample), dd)
    m3 <- fit(y ~ z * rootsize + system * rootsize + (1 | root_sample), dd)
    g0 <- fit(y ~ genotype + system * rootsize + (1 | root_sample), dd)
    g1 <- fit(y ~ z + genotype + system * rootsize + (1 | root_sample), dd)
    nb <- names(fixef(m1)); L1 <- as.numeric(nb == "z")
    e1 <- kr_lin(m1, L1); t1 <- kr_test(m1, m0)
    q1[[length(q1) + 1]] <- data.table(response = r, trait = tr, slope = e1[["est"]], se = e1[["se"]], ddf = t1[["ddf"]],
      lo = ci(e1)[["lo"]], hi = ci(e1)[["hi"]], slope_sd = e1[["est"]] / sd_y, F = t1[["F"]], p = t1[["p"]],
      singular = isSingular(m1), sd_root_sample = attr(VarCorr(m1)$root_sample, "stddev"), sigma = sigma(m1))
    # Q2: soil-specific slopes and interaction
    nb2 <- names(fixef(m2)); int2 <- grep("^z:system", nb2, value = TRUE)
    t2 <- kr_test(m2, m1)
    sl <- lapply(lv_sys, function(s) { L <- as.numeric(nb2 == "z"); if (s != lv_sys[1]) L <- L + as.numeric(nb2 == paste0("z:system", s)); kr_lin(m2, L) })
    q2[[length(q2) + 1]] <- data.table(response = r, trait = tr, level = lv_sys,
      slope = sapply(sl, `[[`, "est"), se = sapply(sl, `[[`, "se"), lo = sapply(sl, function(x) ci(x)[["lo"]]),
      hi = sapply(sl, function(x) ci(x)[["hi"]]), p_slope = sapply(sl, `[[`, "p"), slope_sd = sapply(sl, `[[`, "est") / sd_y,
      F_int = t2[["F"]], ddf_int = t2[["ddf"]], p_int = t2[["p"]], t_int = fixef(m2)[[int2]] / sqrt(as.matrix(vcovAdj(m2))[int2, int2]))
    # Q3: size-specific slopes and interaction
    nb3 <- names(fixef(m3)); int3 <- grep("^z:rootsize", nb3, value = TRUE)
    t3 <- kr_test(m3, m1)
    sl3 <- lapply(lv_size, function(s) { L <- as.numeric(nb3 == "z"); if (s != lv_size[1]) L <- L + as.numeric(nb3 == paste0("z:rootsize", s)); kr_lin(m3, L) })
    q3[[length(q3) + 1]] <- data.table(response = r, trait = tr, level = lv_size,
      slope = sapply(sl3, `[[`, "est"), se = sapply(sl3, `[[`, "se"), lo = sapply(sl3, function(x) ci(x)[["lo"]]),
      hi = sapply(sl3, function(x) ci(x)[["hi"]]), p_slope = sapply(sl3, `[[`, "p"), slope_sd = sapply(sl3, `[[`, "est") / sd_y,
      F_int = t3[["F"]], ddf_int = t3[["ddf"]], p_int = t3[["p"]], t_int = fixef(m3)[[int3]] / sqrt(as.matrix(vcovAdj(m3))[int3, int3]))
    # S1: within-genotype sensitivity
    eg <- kr_lin(g1, as.numeric(names(fixef(g1)) == "z")); tg <- kr_test(g1, g0)
    s1[[length(s1) + 1]] <- data.table(response = r, trait = tr, slope = eg[["est"]], lo = ci(eg)[["lo"]], hi = ci(eg)[["hi"]],
      slope_sd = eg[["est"]] / sd_y, p = tg[["p"]])
    # checks: fixed-effects-only lm and control-referenced response give the same slope
    res1 <- residuals(m1)
    chk[[length(chk) + 1]] <- data.table(response = r, trait = tr, slope_mixed = e1[["est"]],
      shapiro_p = shapiro.test(res1)$p.value, bartlett_p = bartlett.test(res1, interaction(dd$system, dd$rootsize))$p.value,
      slope_lm = coef(lm(y ~ z + system * rootsize, dd))[["z"]],
      slope_delta = fixef(fit(dy ~ z + system * rootsize + (1 | root_sample), dd))[["z"]])
  }
  cat("done", r, "\n")
}
q1 <- rbindlist(q1); q2 <- rbindlist(q2); q3 <- rbindlist(q3); s1 <- rbindlist(s1); chk <- rbindlist(chk)

# ---- multiplicity: BH within each question (112 main-set tests; all 154 for q_all22) ----
MAIN <- load_data()$main_traits
bh_main <- function(p, tr) { q <- rep(NA_real_, length(p)); i <- tr %in% MAIN; q[i] <- p.adjust(p[i], "BH"); q }
q1[, `:=`(in_main = trait %in% MAIN, q = bh_main(p, trait), q_all22 = p.adjust(p, "BH"))]
s1[, `:=`(in_main = trait %in% MAIN, q = bh_main(p, trait), q_all22 = p.adjust(p, "BH"))]
i2 <- unique(q2[, .(response, trait, p_int)])[, `:=`(q_int = bh_main(p_int, trait), q_int_all22 = p.adjust(p_int, "BH"))]
q2 <- i2[, .(response, trait, q_int, q_int_all22)][q2, on = .(response, trait)][, in_main := trait %in% MAIN]
i3 <- unique(q3[, .(response, trait, p_int)])[, `:=`(q_int = bh_main(p_int, trait), q_int_all22 = p.adjust(p_int, "BH"))]
q3 <- i3[, .(response, trait, q_int, q_int_all22)][q3, on = .(response, trait)][, in_main := trait %in% MAIN]
call <- function(q) fifelse(is.na(q), "not in main set", fifelse(q < Q_SUPPORTED, "supported", fifelse(q < Q_SUGGESTIVE, "suggestive", "not detected")))
q1[, status := call(q)]; s1[, status := call(q)]; q2[, status := call(q_int)]; q3[, status := call(q_int)]

# ---- Q3: information within root size ----
rng <- rbindlist(lapply(TRAITS, function(tr) data.table(trait = tr, sd_all = sd(d[[tr]]),
  sd_coarse = sd(d[rootsize == lv_size[1]][[tr]]), sd_fine = sd(d[rootsize == lv_size[2]][[tr]]))))
rng[, within_ratio := pmin(sd_coarse, sd_fine) / sd_all][, low_info := within_ratio < LOW_INFO_SD]
q3 <- rng[, .(trait, within_ratio, low_info)][q3, on = "trait"]

for (x in c("q1", "q2", "q3", "s1")) { y <- get(x); y[, `:=`(group = TRAIT_GROUP[trait], trait_label = TRAIT_LAB[trait], response_label = RESP_LAB[response])] }
fwrite(q1, file.path(TAB_DIR, "q1_trait_effects.csv")); fwrite(s1, file.path(TAB_DIR, "q1_sensitivity_genotype.csv"))
fwrite(q2, file.path(TAB_DIR, "q2_soil_interaction.csv")); fwrite(q3, file.path(TAB_DIR, "q3_size_interaction.csv"))
fwrite(rng, file.path(TAB_DIR, "trait_range_by_size.csv")); fwrite(chk, file.path(TAB_DIR, "model_checks.csv"))
saveRDS(list(q1 = q1, q2 = q2, q3 = q3, s1 = s1, rng = rng, chk = chk), file.path(RDS_DIR, "models.rds"))
