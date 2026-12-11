# ==============================================================================
# 04_pca.R  -- principal component analyses of the root traits
#   (A) PCA of the 16 main-set traits (z-scored). Components with eigenvalue > 1 are used as predictors in
#       the Q1-Q3 mixed models of 02 (BH-FDR over components x 7 responses within each question); their
#       association with root size, genotype and soil history is described by R2.
#   (B) PCA of the 7 main-set cell-wall traits: PC1 summarises the Q2 pattern; PC1 x soil history is tested
#       for every response, within each root size, and after adjusting for genotype x soil history.
#   Checks with one row per root sample (n = 22): trait correlations, |r| > 0.9 screening, PCA.
# Models: y ~ x (+ x:system | + x:rootsize) + system*rootsize + (1 | root_sample); Kenward-Roger tests.
# Manuscript: Section 3.6; Fig. S3 (drawn in 12_figures.R); Supplementary Methods S1.1 and S1.6
# Inputs : results/rds/data.rds
# Outputs: results/tables/pca_*.csv, results/tables/root_sample_level_checks.csv, results/rds/pca.rds
# ==============================================================================

ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
source(file.path(ROOT, "functions", "00_setup.R"))
suppressMessages({ library(lme4); library(pbkrtest) })

inp <- load_data(); d <- inp$data; MAIN <- inp$main_traits
lmr <- function(f, dat) suppressMessages(lmer(f, data = dat, REML = TRUE))
pk  <- function(b, s) KRmodcomp(b, s)$test["Ftest", "p.value"]
orient <- function(pc, ref) { s <- sign(cor(pc$x[, 1], d[[ref]])); pc$x[, 1] <- s * pc$x[, 1]; pc$rotation[, 1] <- s * pc$rotation[, 1]; pc }

# fit Q1-Q3 for one composite predictor x (unit SD) and one response
fit_q <- function(x, r, dat = d) {
  dd <- data.table(y = dat[[r]], x = as.numeric(scale(x)), system = dat$system, rootsize = dat$rootsize,
                   genotype = dat$genotype, root_sample = dat$root_sample)
  m0 <- lmr(y ~ system * rootsize + (1 | root_sample), dd); m1 <- lmr(y ~ x + system * rootsize + (1 | root_sample), dd)
  m2 <- lmr(y ~ x * system + system * rootsize + (1 | root_sample), dd); m3 <- lmr(y ~ x * rootsize + system * rootsize + (1 | root_sample), dd)
  g1 <- lmr(y ~ x * system + genotype * system + system * rootsize + (1 | root_sample), dd)
  g0 <- lmr(y ~ x + genotype * system + system * rootsize + (1 | root_sample), dd)
  b2 <- fixef(m2); b3 <- fixef(m3)
  data.table(response = r, slope = fixef(m1)[["x"]], slope_sd = fixef(m1)[["x"]] / sd(dd$y), p_q1 = pk(m1, m0),
             slope_prairie = b2[["x"]], slope_switchgrass = b2[["x"]] + b2[["x:systemSwitchgrass"]], p_q2 = pk(m2, m1),
             p_q2_adj_genotype = pk(g1, g0),
             slope_coarse = b3[["x"]], slope_fine = b3[["x"]] + b3[["x:rootsizeFine_roots"]], p_q3 = pk(m3, m1))
}

# ---- (A) trait-space PCA ----
pa <- prcomp(d[, MAIN, with = FALSE], scale. = TRUE)
ev <- pa$sdev^2; k <- sum(ev > 1); pa <- orient(pa, "root_surface_area_mm2")
pa22 <- prcomp(d[, TRAITS, with = FALSE], scale. = TRUE)
var_tab <- data.table(component = paste0("PC", seq_along(ev)), eigenvalue = ev, var_explained = ev / sum(ev), cumulative = cumsum(ev) / sum(ev),
                      var_explained_22 = c(pa22$sdev^2 / sum(pa22$sdev^2), rep(NA, max(0, length(ev) - length(pa22$sdev))))[seq_along(ev)])
load_A <- data.table(trait = rownames(pa$rotation), group = TRAIT_GROUP[rownames(pa$rotation)], round(pa$rotation[, 1:k], 3))
# what structures the components: R2 of each PC on soil history, root size and genotype (root traits do not depend on soil)
struct <- rbindlist(lapply(seq_len(k), function(i) data.table(component = paste0("PC", i),
  r2_rootsize = summary(lm(pa$x[, i] ~ d$rootsize))$r.squared, r2_genotype = summary(lm(pa$x[, i] ~ d$genotype))$r.squared,
  r2_system = summary(lm(pa$x[, i] ~ d$system))$r.squared)))
resA <- rbindlist(lapply(seq_len(k), function(i) rbindlist(lapply(RESPONSES, function(r) fit_q(pa$x[, i], r)))[, component := paste0("PC", i)]))
resA[, `:=`(q_q1 = p.adjust(p_q1, "BH"), q_q2 = p.adjust(p_q2, "BH"), q_q3 = p.adjust(p_q3, "BH"))]

# ---- (B) cell-wall PCA (main-set cell-wall traits) ----
CW <- intersect(CELLWALL, MAIN)
pb <- orient(prcomp(d[, CW, with = FALSE], scale. = TRUE), "xylose")
evb <- pb$sdev^2
load_B <- data.table(trait = rownames(pb$rotation), round(pb$rotation[, 1:2], 3))
pc1 <- pb$x[, 1]
resB <- rbindlist(lapply(RESPONSES, function(r) fit_q(pc1, r)))[, q_q2 := p.adjust(p_q2, "BH")]
bysize <- rbindlist(lapply(c("cellobiohydrolase", "xylanase"), function(r) rbindlist(lapply(levels(d$rootsize), function(sz) {
  s <- d[rootsize == sz]; x <- (pc1[d$rootsize == sz] - mean(pc1)) / sd(pc1)
  dd <- data.table(y = s[[r]], x = x, system = s$system, root_sample = droplevels(s$root_sample))
  a1 <- lmr(y ~ x * system + (1 | root_sample), dd); a0 <- lmr(y ~ x + system + (1 | root_sample), dd); b <- fixef(a1)
  data.table(response = r, rootsize = sz, n = nrow(s), slope_prairie = b[["x"]], slope_switchgrass = b[["x"]] + b[["x:systemSwitchgrass"]],
             p_int = pk(a1, a0)) }))))
pc1_r2_genotype <- summary(lm(pc1 ~ d$genotype))$r.squared

fwrite(var_tab, file.path(TAB_DIR, "pca_traits_variance.csv")); fwrite(load_A, file.path(TAB_DIR, "pca_traits_loadings.csv"))
fwrite(struct, file.path(TAB_DIR, "pca_traits_structure.csv")); fwrite(resA, file.path(TAB_DIR, "pca_traits_models.csv"))
fwrite(load_B, file.path(TAB_DIR, "pca_cellwall_loadings.csv")); fwrite(resB, file.path(TAB_DIR, "pca_cellwall_models.csv"))
fwrite(bysize, file.path(TAB_DIR, "pca_cellwall_by_rootsize.csv"))
saveRDS(list(pa = pa, k = k, var_tab = var_tab, load_A = load_A, struct = struct, resA = resA, pb = pb, evb = evb, load_B = load_B,
             pc1 = pc1, resB = resB, bysize = bysize, pc1_r2_genotype = pc1_r2_genotype), file.path(RDS_DIR, "pca.rds"))

# ---- one row per root sample (n = 22; chemistry is shared by the two incubations, morphology averaged) ----
# (a) trait correlations and the |r| > 0.9 screening; (b) PCA variance explained and loadings, against the 43-row versions
rs <- d[, c(lapply(.SD, mean), .(genotype = genotype[1], rootsize = rootsize[1], n = .N)), by = root_sample, .SDcols = TRAITS]
t21 <- c(MORPH, CELLWALL, setdiff(ROOTCHEM, "mlg"))
c43 <- cor(as.matrix(d[, ..TRAITS])); c22 <- cor(as.matrix(rs[, ..TRAITS]))
fc <- function(X) colnames(X)[caret::findCorrelation(cor(X), cutoff = 0.9)]
ve <- function(p) 100 * p$sdev^2 / sum(p$sdev^2)
p43 <- prcomp(d[, ..MAIN], scale. = TRUE); p22 <- prcomp(rs[, ..MAIN], scale. = TRUE)
w43 <- prcomp(d[, ..CW], scale. = TRUE); w22 <- prcomp(rs[, ..CW], scale. = TRUE)
rows22 <- rbind(
  data.table(check = "correlations: max |r43 - r22|", value = max(abs(c43 - c22))),
  data.table(check = "correlations: median |r43 - r22|", value = median(abs(c43 - c22)[upper.tri(c43)])),
  data.table(check = "dropped at |r| > 0.9, 43 rows (21 traits)", value = NA_real_, note = paste(fc(as.matrix(d[, ..t21])), collapse = ", ")),
  data.table(check = "dropped at |r| > 0.9, 22 rows (21 traits)", value = NA_real_, note = paste(fc(as.matrix(rs[, ..t21])), collapse = ", ")),
  data.table(check = paste0("PCA 16 traits, PC", 1:4, " variance %, 43 rows"), value = ve(p43)[1:4]),
  data.table(check = paste0("PCA 16 traits, PC", 1:4, " variance %, 22 rows"), value = ve(p22)[1:4]),
  data.table(check = paste0("PCA 16 traits, PC", 1:4, " |cor| of loadings 43 vs 22 rows"),
             value = abs(diag(cor(p43$rotation[, 1:4], p22$rotation[, 1:4])))),
  data.table(check = "cell-wall PC1 variance %, 43 / 22 rows", value = ve(w43)[1], note = sprintf("%.1f", ve(w22)[1])),
  data.table(check = "cell-wall PC1 |cor| of loadings 43 vs 22 rows", value = abs(cor(w43$rotation[, 1], w22$rotation[, 1]))), fill = TRUE)
fwrite(rows22, file.path(TAB_DIR, "root_sample_level_checks.csv"))
print(rows22)

