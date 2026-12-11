# ==============================================================================
# 06_rda.R  -- design-factor tests by (partial) redundancy analysis (vegan)
#   enzymes (5 activities, z-scored; 43 incubations): enzymes ~ rootsize + system + genotype (sequential and
#     marginal tests) and the partial RDA enzymes ~ genotype | system + rootsize, i.e. does genotype explain
#     enzyme variation beyond soil history and root size (the condition for leaving genotype out of the
#     machine-learning predictors)
#   root traits (z-scored), one row per root sample (n = 22; chemistry is measured once per root sample,
#     morphology is averaged): traits ~ rootsize + genotype, for the 22 traits and the 16-trait set; the
#     per-incubation version (43 rows) is kept for comparison only; MLG ~ rootsize + genotype
#   enzymes again with permutations that keep the two incubations of a root sample together
# 9999 permutations; R2 = share of the total variance.
# Manuscript: Section 3.5; Table S2; Supplementary Methods S1.2
# Inputs : results/rds/data.rds
# Outputs: results/tables/{rda_design_tests, rda_mlg_genotype, rda_enzymes_paired_permutation}.csv
# ==============================================================================

ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
source(file.path(ROOT, "functions", "00_setup.R"))
suppressMessages({ library(vegan); library(permute) })
set.seed(1122)
inp <- load_data(); d <- inp$data; MAIN <- inp$main_traits; NPERM <- 9999

tidy <- function(m, a, matrix, units, test) {
  r <- data.table(matrix = matrix, units = units, test = test, term = rownames(a), df = a$Df, F = a$F, p = a$`Pr(>F)`,
                  R2 = a$Variance / m$tot.chi)
  r[term == "Model", term := "genotype"][term == "Residual", R2 := NA_real_][] }
z <- function(x) as.data.frame(scale(x))

# enzymes, 43 incubations
fac <- as.data.frame(d[, .(rootsize, system, genotype)])
Yz <- z(d[, ENZYMES, with = FALSE])
m_enz <- rda(Yz ~ rootsize + system + genotype, data = fac)
m_gen <- rda(Yz ~ genotype + Condition(system + rootsize), data = fac)

# root traits per root sample (22 rows)
rs <- d[, c(lapply(.SD, mean), .(rootsize = rootsize[1], genotype = genotype[1], n_incub = .N)), by = root_sample, .SDcols = TRAITS]
stopifnot(nrow(rs) == 22, d[, uniqueN(genotype), by = root_sample][, all(V1 == 1)])
chem <- setdiff(TRAITS, MORPH)
stopifnot(d[, lapply(.SD, uniqueN), by = root_sample, .SDcols = chem][, all(unlist(.SD[, -1]) == 1)])   # chemistry shared within root sample
facr <- as.data.frame(rs[, .(rootsize, genotype)])
m_t22 <- rda(z(rs[, TRAITS, with = FALSE]) ~ rootsize + genotype, data = facr)
m_t16 <- rda(z(rs[, MAIN, with = FALSE]) ~ rootsize + genotype, data = facr)
m_t43 <- rda(z(d[, TRAITS, with = FALSE]) ~ rootsize + system + genotype, data = fac)

res <- rbind(
  tidy(m_enz, anova(m_enz, by = "terms",  permutations = NPERM), "enzymes", "43 incubations", "sequential"),
  tidy(m_enz, anova(m_enz, by = "margin", permutations = NPERM), "enzymes", "43 incubations", "marginal"),
  tidy(m_gen, anova(m_gen, permutations = NPERM), "enzymes", "43 incubations", "partial"),
  tidy(m_t22, anova(m_t22, by = "terms",  permutations = NPERM), "root traits", "22 root samples", "sequential"),
  tidy(m_t22, anova(m_t22, by = "margin", permutations = NPERM), "root traits", "22 root samples", "marginal"),
  tidy(m_t16, anova(m_t16, by = "margin", permutations = NPERM), "root traits, decorrelated set (16)", "22 root samples", "marginal"),
  tidy(m_t43, anova(m_t43, by = "margin", permutations = NPERM), "root traits, per incubation (as before)", "43 incubations", "marginal"))
res[, matrix := factor(matrix, unique(matrix))]
fwrite(res[, .(matrix, units, test, term, df, R2, F, p)], file.path(TAB_DIR, "rda_design_tests.csv"))

# MLG alone: how much of its variance genotype and root size explain (the engineered trait)
mlg_r2 <- summary(lm(scale(mlg) ~ rootsize + genotype, rs))$r.squared
mlg_g <- anova(lm(mlg ~ rootsize, rs), lm(mlg ~ rootsize + genotype, rs))
fwrite(data.table(trait = "mlg", units = "22 root samples", r2_rootsize_genotype = mlg_r2,
                  r2_genotype_partial = 1 - sum(resid(lm(mlg ~ rootsize + genotype, rs))^2) / sum(resid(lm(mlg ~ rootsize, rs))^2),
                  F_genotype = mlg_g$F[2], p_genotype = mlg_g$`Pr(>F)`[2]), file.path(TAB_DIR, "rda_mlg_genotype.csv"))

# ---- enzyme RDA with permutations that respect the pairing (42 incubations of the 21 complete pairs) ----
# whole root samples are permuted for the between-sample factors (genotype, root size); soil history is permuted
# within root samples. The free-permutation p of the same models is reported alongside.
pr <- d[, .N, by = root_sample][N == 2, root_sample]; dp <- d[root_sample %in% pr][order(root_sample, system)]
Yp <- scale(as.matrix(dp[, ..ENZYMES])); dp[, root_sample := droplevels(factor(root_sample))]
set.seed(1)
h_between <- how(plots = Plots(strata = dp$root_sample, type = "free"), within = Within(type = "none"), nperm = NPERM)
h_within  <- how(blocks = dp$root_sample, within = Within(type = "free"), nperm = NPERM)
mg <- rda(Yp ~ genotype + Condition(system + rootsize), data = dp)
ms <- rda(Yp ~ system + Condition(rootsize + genotype), data = dp)
mr <- rda(Yp ~ rootsize + Condition(system + genotype), data = dp)
pg <- c(anova(mg, permutations = NPERM)$`Pr(>F)`[1], anova(mg, permutations = h_between)$`Pr(>F)`[1])
pz <- c(anova(mr, permutations = NPERM)$`Pr(>F)`[1], anova(mr, permutations = h_between)$`Pr(>F)`[1])
ps <- c(anova(ms, permutations = NPERM)$`Pr(>F)`[1], anova(ms, permutations = h_within)$`Pr(>F)`[1])
paired <- data.table(term = c("genotype", "rootsize", "system"), units = "42 incubations (21 complete pairs)",
                     R2_partial = c(RsquareAdj(mg)$r.squared, RsquareAdj(mr)$r.squared, RsquareAdj(ms)$r.squared),
                     p_free = c(pg[1], pz[1], ps[1]), p_paired = c(pg[2], pz[2], ps[2]),
                     permutation = c("root samples as units", "root samples as units", "within root samples"))
fwrite(paired, file.path(TAB_DIR, "rda_enzymes_paired_permutation.csv"))
print(res[, .(matrix, units, test, term, df, R2 = round(R2, 3), F = round(F, 2), p)]); print(paired)

