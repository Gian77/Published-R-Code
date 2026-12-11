# ==============================================================================
# 03_q2_robustness.R  -- robustness of the trait x soil-history (Q2) interactions
#   (1) correlations among the traits involved in the Q2 interactions with q < 0.10
#   (2) stability of every such interaction: refitted leaving out each genotype (4) and each root sample (22)
#   (3) confounding: + genotype x soil history; + trait x root size; genotype x soil history alone
#   (4) trait x soil history within each root-size class (exploratory)
#   (5) model assumptions: log-transformed response; unequal residual variance per soil x root-size group (nlme varIdent)
#   (6) field block (soil history x replicate) as an additional random intercept
#   (7) the four leading interactions (cellobiohydrolase, xylanase x xylose, mannose) without each genotype
#   (8) source plant as an additional random intercept; trait x soil history x root size interaction
# Same Q2 model as 02: y ~ x*system + system*rootsize + (1 | root_sample); Kenward-Roger tests (pbkrtest).
# Manuscript: Sections 3.2 and 3.6; Table S6; Supplementary Methods S1.5
# Inputs : results/rds/data.rds, results/rds/models.rds
# Outputs: results/tables/q2_{correlations, jackknife, confounding, by_rootsize, assumptions, block,
#          loo_genotype, plant_3way}.csv; results/rds/q2_robustness.rds
# ==============================================================================

ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
source(file.path(ROOT, "functions", "00_setup.R"))
suppressMessages({ library(lme4); library(pbkrtest); library(nlme) })

inp <- load_data(); d <- inp$data; MAIN <- inp$main_traits; m <- readRDS(file.path(RDS_DIR, "models.rds"))
d[, block := interaction(system, rep, drop = TRUE)]
hits <- unique(m$q2[in_main == TRUE & q_int < Q_SUGGESTIVE, .(response, trait, q_int)])
FOCUS_T <- c("xylose", "mannose"); FOCUS_R <- unique(hits$response)
stopifnot(all(FOCUS_T %in% hits$trait))
lmr <- function(f, dat) suppressMessages(lmer(f, data = dat, REML = TRUE))
pk <- function(b, s) KRmodcomp(b, s)$test["Ftest", "p.value"]
mk <- function(dat, r, tr) data.table(y = dat[[r]], ly = log(dat[[r]]), x = as.numeric(scale(dat[[tr]])), system = dat$system,
  rootsize = dat$rootsize, genotype = dat$genotype, block = droplevels(dat$block), cell = interaction(dat$system, dat$rootsize),
  root_sample = droplevels(dat$root_sample))
q2_fit <- function(dd) {
  m2 <- lmr(y ~ x * system + system * rootsize + (1 | root_sample), dd); m1 <- lmr(y ~ x + system * rootsize + (1 | root_sample), dd)
  b <- fixef(m2); list(int = b[["x:systemSwitchgrass"]], p = pk(m2, m1), prairie = b[["x"]], switchgrass = b[["x"]] + b[["x:systemSwitchgrass"]])
}

# (1) correlations
cr_t <- cor(d[, unique(hits$trait), with = FALSE]); cr_r <- cor(d[, FOCUS_R, with = FALSE])
corr_long <- as.data.table(as.table(cr_t))[as.integer(factor(V1, levels = rownames(cr_t))) < as.integer(factor(V2, levels = rownames(cr_t)))]
setnames(corr_long, c("trait_a", "trait_b", "r"))

# (2) stability of every hit
jk <- rbindlist(lapply(seq_len(nrow(hits)), function(i) {
  r <- hits$response[i]; tr <- hits$trait[i]; full <- q2_fit(mk(d, r, tr))
  dg <- rbindlist(lapply(levels(d$genotype), function(g) { f <- q2_fit(mk(d[genotype != g], r, tr)); data.table(left_out = g, int = f$int, p = f$p) }))
  ds <- rbindlist(lapply(levels(d$root_sample), function(s) { f <- q2_fit(mk(d[root_sample != s], r, tr)); data.table(left_out = s, int = f$int, p = f$p) }))
  data.table(response = r, trait = tr, q_int = hits$q_int[i], int_full = full$int, p_full = full$p,
             geno_same_sign = mean(sign(dg$int) == sign(full$int)), geno_max_p = max(dg$p), geno_worst = dg[which.max(p), left_out],
             sample_same_sign = mean(sign(ds$int) == sign(full$int)), sample_max_p = max(ds$p))
}))

# (3)-(6) on the focus traits
grid <- CJ(response = FOCUS_R, trait = FOCUS_T)
conf <- rbindlist(lapply(seq_len(nrow(grid)), function(i) { r <- grid$response[i]; tr <- grid$trait[i]; dd <- mk(d, r, tr)
  a1 <- lmr(y ~ x * system + system * rootsize + (1 | root_sample), dd); a0 <- lmr(y ~ x + system * rootsize + (1 | root_sample), dd)
  g1 <- lmr(y ~ x * system + genotype * system + system * rootsize + (1 | root_sample), dd)
  g0 <- lmr(y ~ x + genotype * system + system * rootsize + (1 | root_sample), dd)
  z1 <- lmr(y ~ x * system + x * rootsize + system * rootsize + (1 | root_sample), dd)
  z0 <- lmr(y ~ x * rootsize + system * rootsize + (1 | root_sample), dd)
  gg1 <- lmr(y ~ genotype * system + system * rootsize + (1 | root_sample), dd); gg0 <- lmr(y ~ genotype + system * rootsize + (1 | root_sample), dd)
  k <- "x:systemSwitchgrass"
  data.table(response = r, trait = tr, int = fixef(a1)[[k]], p = pk(a1, a0), int_adj_genotype = fixef(g1)[[k]], p_adj_genotype = pk(g1, g0),
             int_adj_size = fixef(z1)[[k]], p_adj_size = pk(z1, z0), p_genotype_x_soil = pk(gg1, gg0),
             r2_trait_by_genotype = summary(lm(dd$x ~ dd$genotype))$r.squared) }))
bysize <- rbindlist(lapply(seq_len(nrow(grid)), function(i) { r <- grid$response[i]; tr <- grid$trait[i]
  rbindlist(lapply(levels(d$rootsize), function(sz) { s <- d[rootsize == sz]
    dd <- data.table(y = s[[r]], x = (s[[tr]] - mean(d[[tr]])) / sd(d[[tr]]), system = s$system, root_sample = droplevels(s$root_sample))
    a1 <- lmr(y ~ x * system + (1 | root_sample), dd); a0 <- lmr(y ~ x + system + (1 | root_sample), dd); b <- fixef(a1)
    data.table(response = r, trait = tr, rootsize = sz, n = nrow(s), slope_prairie = b[["x"]],
               slope_switchgrass = b[["x"]] + b[["x:systemSwitchgrass"]], p_int = pk(a1, a0)) })) }))
assump <- rbindlist(lapply(seq_len(nrow(grid)), function(i) { r <- grid$response[i]; tr <- grid$trait[i]; dd <- mk(d, r, tr)
  l1 <- lmr(ly ~ x * system + system * rootsize + (1 | root_sample), dd); l0 <- lmr(ly ~ x + system * rootsize + (1 | root_sample), dd)
  h1 <- lme(y ~ x * system + system * rootsize, random = ~ 1 | root_sample, weights = varIdent(form = ~ 1 | cell), data = dd, method = "REML")
  data.table(response = r, trait = tr, int_log = fixef(l1)[["x:systemSwitchgrass"]], p_log = pk(l1, l0),
             int_unequal_var = fixef(h1)[["x:systemSwitchgrass"]], p_unequal_var = anova(h1)["x:system", "p-value"]) }))
block <- rbindlist(lapply(seq_len(nrow(grid)), function(i) { r <- grid$response[i]; tr <- grid$trait[i]; dd <- mk(d, r, tr)
  b1 <- lmr(y ~ x * system + system * rootsize + (1 | root_sample) + (1 | block), dd); b0 <- lmr(y ~ x + system * rootsize + (1 | root_sample) + (1 | block), dd)
  vc <- as.data.frame(VarCorr(b1))
  data.table(response = r, trait = tr, n_blocks = uniqueN(dd$block), sd_block = vc$sdcor[vc$grp == "block"],
             int_block = fixef(b1)[["x:systemSwitchgrass"]], p_block = pk(b1, b0), ddf_block = KRmodcomp(b1, b0)$test["Ftest", "ddf"]) }))

# (7) the four leading interactions without each genotype (estimates; trait z-scored on the data used)
loo_genotype <- rbindlist(lapply(seq_len(nrow(grid)), function(i) { r <- grid$response[i]; tr <- grid$trait[i]
  full <- q2_fit(mk(d, r, tr))
  rbind(data.table(response = r, trait = tr, left_out = "none", int = full$int, p = full$p),
        rbindlist(lapply(levels(d$genotype), function(g) { f <- q2_fit(mk(d[genotype != g], r, tr))
          data.table(response = r, trait = tr, left_out = g, int = f$int, p = f$p) }))) }))
loo_genotype[, change_pct := 100 * (int / int[left_out == "none"] - 1), by = .(response, trait)]

# (8) source plant as an additional random intercept (assumes that root samples with the same genotype and
#     replicate came from the same plant), and the trait x soil history x root size interaction
d[, plant := interaction(genotype, rep, drop = TRUE)]
plant3 <- rbindlist(lapply(seq_len(nrow(grid)), function(i) { r <- grid$response[i]; tr <- grid$trait[i]
  dd <- copy(d); dd[, x := as.numeric(scale(get(tr)))]; dd[, y := get(r)]
  m1 <- lmr(y ~ x * system + system * rootsize + (1 | plant) + (1 | root_sample), dd)
  m0 <- lmr(y ~ x + system * rootsize + (1 | plant) + (1 | root_sample), dd)
  vc <- as.data.frame(VarCorr(m1))
  t1 <- lmr(y ~ x * system * rootsize + (1 | root_sample), dd)
  t0 <- lmr(y ~ x * system + x * rootsize + system * rootsize + (1 | root_sample), dd)
  data.table(response = r, trait = tr, int_plant = fixef(m1)[["x:systemSwitchgrass"]], p_plant = pk(m1, m0),
             sd_plant = vc$sdcor[vc$grp == "plant"], sd_root_sample = vc$sdcor[vc$grp == "root_sample"],
             int_3way = fixef(t1)[grep("x:system.*:rootsize", names(fixef(t1)))], p_3way = pk(t1, t0)) }))

fwrite(corr_long, file.path(TAB_DIR, "q2_correlations.csv")); fwrite(jk, file.path(TAB_DIR, "q2_jackknife.csv"))
fwrite(conf, file.path(TAB_DIR, "q2_confounding.csv")); fwrite(bysize, file.path(TAB_DIR, "q2_by_rootsize.csv"))
fwrite(assump, file.path(TAB_DIR, "q2_assumptions.csv")); fwrite(block, file.path(TAB_DIR, "q2_block.csv"))
fwrite(loo_genotype, file.path(TAB_DIR, "q2_loo_genotype.csv")); fwrite(plant3, file.path(TAB_DIR, "q2_plant_3way.csv"))
saveRDS(list(hits = hits, cr_t = cr_t, cr_r = cr_r, corr_long = corr_long, jk = jk, conf = conf, bysize = bysize, assump = assump,
             block = block, loo_genotype = loo_genotype, plant3 = plant3, focus_traits = FOCUS_T, focus_responses = FOCUS_R),
        file.path(RDS_DIR, "q2_robustness.rds"))
