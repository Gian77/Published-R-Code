# ==============================================================================
# 07_multiscale.R  -- exploratory multi-scale trait-enzyme associations (16 traits x 7 responses = 112 pairs)
# Every level of comparison is fitted for every pair and reported side by side:
#   A  within soil x root size     y ~ x + system*rootsize + (1 | root_sample)          (= Q1 of 02)
#   B  both root sizes together    y ~ x + system + (1 | root_sample)                   within each soil history
#   Bs   soil-specific, pooled     y ~ x*system + (1 | root_sample)                     slopes per soil across both root sizes
#   C  all incubations together    y ~ x + (1 | root_sample)
#   D  each root size separately   coarse and fine slopes of y ~ x*rootsize + system*rootsize + (1 | root_sample)   (= Q3 of 02)
# Kenward-Roger tests, BH-FDR within each level over the 112 tests. Family-wise max-|t| permutation per level: trait
# profiles permuted among root samples (both incubations of a root sample moved together, soil assignment unchanged;
# only the 21 complete pairs are permuted), freely for B, Bs and C and within root size for A and D; 500 permutations.
# A pooled association (B, C) is labelled "continuous across root sizes" (consistent) when the coarse and fine slopes (D) have the sign of
# the pooled slope, otherwise a "root-size contrast" (column *_pattern).
# Manuscript: Section 3.4; Fig. 4 (levels B and C; drawn in 12_figures.R); Table S4c; Supplementary Methods S1.4
# Inputs : results/rds/data.rds, results/rds/models.rds
# Outputs: results/tables/scales_{all_pairs, long, familywise, counts, hits}.csv, results/rds/scales.rds
# Set NCORES to use more cores (parallel::mclapply; on Windows use NCORES=1).
# ==============================================================================

ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
source(file.path(ROOT, "functions", "00_setup.R"))
suppressMessages({ library(lme4); library(pbkrtest); library(parallel) })
NC <- as.integer(Sys.getenv("NCORES", "4")); NPERM <- as.integer(Sys.getenv("NPERM", "500"))
inp <- load_data(); d <- inp$data; MAIN <- inp$main_traits; m02 <- readRDS(file.path(RDS_DIR, "models.rds"))
lmr <- function(f, dat) suppressMessages(lmer(f, data = dat, REML = TRUE))
kr  <- function(b, s) { k <- KRmodcomp(b, s)$test["Ftest", ]; c(ddf = k$ddf, p = k$p.value) }
lin <- function(m, L) { b <- fixef(m); V <- as.matrix(vcovAdj(m)); c(est = sum(L * b), se = sqrt(drop(t(L) %*% V %*% L)),
  p = KRmodcomp(m, matrix(L, nrow = 1))$test["Ftest", "p.value"]) }
mk <- function(r, tr, dat) data.table(y = dat[[r]], x = as.numeric(scale(dat[[tr]])), system = dat$system, rootsize = dat$rootsize,
                                       root_sample = dat$root_sample)
FA0 <- y ~ system * rootsize + (1 | root_sample); FA <- y ~ x + system * rootsize + (1 | root_sample)
FB0 <- y ~ system + (1 | root_sample);            FB <- y ~ x + system + (1 | root_sample); FBs <- y ~ x * system + (1 | root_sample)
FC0 <- y ~ 1 + (1 | root_sample);                 FC <- y ~ x + (1 | root_sample)
FD  <- y ~ x * rootsize + system * rootsize + (1 | root_sample)

# ---------- observed fits ----------
grid <- CJ(response = RESPONSES, trait = MAIN, sorted = FALSE)
fit_pair <- function(r, tr) {
  dd <- mk(r, tr, d); sdy <- sd(dd$y)
  a <- lmr(FA, dd); b <- lmr(FB, dd); bs <- lmr(FBs, dd); cc <- lmr(FC, dd); dm <- lmr(FD, dd)
  ea <- lin(a, as.numeric(names(fixef(a)) == "x")); eb <- lin(b, as.numeric(names(fixef(b)) == "x"))
  ec <- lin(cc, as.numeric(names(fixef(cc)) == "x"))
  nbs <- names(fixef(bs)); eP <- lin(bs, as.numeric(nbs == "x")); eS <- lin(bs, as.numeric(nbs %in% c("x", "x:systemSwitchgrass")))
  nd <- names(fixef(dm)); eCo <- lin(dm, as.numeric(nd == "x")); eFi <- lin(dm, as.numeric(nd %in% c("x", "x:rootsizeFine_roots")))
  data.table(response = r, trait = tr, sd_y = sdy,
    A_slope = ea[["est"]], A_se = ea[["se"]], A_p = kr(a, lmr(FA0, dd))[["p"]],
    B_slope = eb[["est"]], B_se = eb[["se"]], B_p = kr(b, lmr(FB0, dd))[["p"]],
    Bs_prairie = eP[["est"]], Bs_prairie_p = eP[["p"]], Bs_switchgrass = eS[["est"]], Bs_switchgrass_p = eS[["p"]], Bs_int_p = kr(bs, b)[["p"]],
    C_slope = ec[["est"]], C_se = ec[["se"]], C_p = kr(cc, lmr(FC0, dd))[["p"]],
    D_coarse = eCo[["est"]], D_coarse_p = eCo[["p"]], D_fine = eFi[["est"]], D_fine_p = eFi[["p"]])
}
S <- rbindlist(mcmapply(fit_pair, grid$response, grid$trait, SIMPLIFY = FALSE, mc.cores = NC))
stopifnot(max(abs(S$A_slope - m02$q1[S, on = .(response, trait)]$slope)) < 1e-6)        # A equals Q1 of step 02
for (k in c("A", "B", "C")) S[, paste0(k, "_q") := p.adjust(get(paste0(k, "_p")), "BH")]
S[, Bs_int_q := p.adjust(Bs_int_p, "BH")]
S[, D_q_coarse := p.adjust(D_coarse_p, "BH")][, D_q_fine := p.adjust(D_fine_p, "BH")]
pattern <- function(pooled, co, fi) fifelse(sign(co) == sign(pooled) & sign(fi) == sign(pooled), "continuous across root sizes", "root-size contrast")
S[, `:=`(B_pattern = pattern(B_slope, D_coarse, D_fine), C_pattern = pattern(C_slope, D_coarse, D_fine))]
S[, `:=`(A_slope_sd = A_slope / sd_y, B_slope_sd = B_slope / sd_y, C_slope_sd = C_slope / sd_y,
         D_coarse_sd = D_coarse / sd_y, D_fine_sd = D_fine / sd_y)]
# share of the trait variance between root sizes (explains why B/C can differ from A)
between <- rbindlist(lapply(MAIN, function(tr) data.table(trait = tr, r2_rootsize = summary(lm(d[[tr]] ~ d$rootsize))$r.squared)))
S <- between[S, on = "trait"]

# ---------- family-wise max-|t| permutation per scale ----------
tvals <- function(dat) {
  out <- matrix(NA_real_, nrow(grid), 6, dimnames = list(NULL, c("A", "B", "Bs", "C", "Dc", "Df"))); i <- 0
  for (j in seq_len(nrow(grid))) { r <- grid$response[j]; tr <- grid$trait[j]; i <- i + 1; dd <- mk(r, tr, dat)   # same order as S
    ta <- coef(summary(lmr(FA, dd))); tb <- coef(summary(lmr(FB, dd))); tbs <- coef(summary(lmr(FBs, dd))); tc <- coef(summary(lmr(FC, dd)))
    md <- lmr(FD, dd); b <- fixef(md); V <- as.matrix(vcov(md)); Lf <- as.numeric(names(b) %in% c("x", "x:rootsizeFine_roots"))
    out[i, ] <- abs(c(ta["x", "t value"], tb["x", "t value"], tbs["x:systemSwitchgrass", "t value"], tc["x", "t value"],
                      coef(summary(md))["x", "t value"], sum(Lf * b) / sqrt(drop(t(Lf) %*% V %*% Lf)))) }
  out }
obs <- tvals(d); obs_max <- apply(obs, 2, max)
stopifnot(max(abs(obs[, "A"] - abs(S$A_slope / S$A_se))) < 0.05 * max(obs[, "A"]))   # rows match S (t ~ slope/SE)
rs_info <- d[, .(rootsize = rootsize[1], n = .N), by = root_sample]
permute <- function(b, within_size) { set.seed(7e5 + b + 1e4 * within_size); dp <- copy(d)
  groups <- if (within_size) split(rs_info[n == 2, as.character(root_sample)], rs_info[n == 2, rootsize]) else list(rs_info[n == 2, as.character(root_sample)])
  for (pr in groups) { to <- sample(pr); for (k in seq_along(pr)) for (soil in levels(d$system))
    dp[root_sample == pr[k] & system == soil, (MAIN) := d[root_sample == to[k] & system == soil, MAIN, with = FALSE]] }
  apply(tvals(dp), 2, max) }
null_free <- do.call(rbind, mclapply(seq_len(NPERM), permute, within_size = FALSE, mc.cores = NC))
null_size <- do.call(rbind, mclapply(seq_len(NPERM), permute, within_size = TRUE, mc.cores = NC))
fw <- function(k, nul) (1 + sum(nul[, k] >= obs_max[[k]])) / (NPERM + 1)
FW <- data.table(scale = c("A within soil x root size", "B both root sizes together", "Bs soil-specific, both root sizes",
                           "C all settings together", "D coarse roots only", "D fine roots only"),
                 permutation = c("within root size", "free", "free", "free", "within root size", "within root size"),
                 observed_max_abs_t = obs_max,
                 p_familywise = c(fw("A", null_size), fw("B", null_free), fw("Bs", null_free), fw("C", null_free), fw("Dc", null_size), fw("Df", null_size)),
                 null_q95 = c(quantile(null_size[, "A"], .95), quantile(null_free[, "B"], .95), quantile(null_free[, "Bs"], .95),
                              quantile(null_free[, "C"], .95), quantile(null_size[, "Dc"], .95), quantile(null_size[, "Df"], .95)))
# per-pair family-wise adjusted p (single-step max-T) for each scale
adj <- function(k, nul) sapply(obs[, k], function(t) (1 + sum(nul[, k] >= t)) / (NPERM + 1))
S[, `:=`(A_pfw = adj("A", null_size), B_pfw = adj("B", null_free), Bs_int_pfw = adj("Bs", null_free), C_pfw = adj("C", null_free),
         D_coarse_pfw = adj("Dc", null_size), D_fine_pfw = adj("Df", null_size))]

# ---------- summary of associations by scale ----------
S[, `:=`(trait_label = TRAIT_LAB[trait], response_label = RESP_LAB[response], group = TRAIT_GROUP[trait])]
long <- rbind(
  S[, .(scale = "A", response, trait, slope = A_slope, slope_sd = A_slope_sd, p = A_p, q = A_q, p_fw = A_pfw, pattern = NA_character_)],
  S[, .(scale = "B", response, trait, slope = B_slope, slope_sd = B_slope_sd, p = B_p, q = B_q, p_fw = B_pfw, pattern = B_pattern)],
  S[, .(scale = "C", response, trait, slope = C_slope, slope_sd = C_slope_sd, p = C_p, q = C_q, p_fw = C_pfw, pattern = C_pattern)],
  S[, .(scale = "D coarse", response, trait, slope = D_coarse, slope_sd = D_coarse_sd, p = D_coarse_p, q = D_q_coarse, p_fw = D_coarse_pfw, pattern = NA_character_)],
  S[, .(scale = "D fine", response, trait, slope = D_fine, slope_sd = D_fine_sd, p = D_fine_p, q = D_q_fine, p_fw = D_fine_pfw, pattern = NA_character_)])
CNT <- long[, .(p05 = sum(p < 0.05), q10 = sum(q < Q_SUGGESTIVE), q05 = sum(q < Q_SUPPORTED), expected_by_chance = round(0.05 * .N, 1)), by = scale]
HITS <- long[q < Q_SUGGESTIVE][order(scale, q)]
fwrite(S, file.path(TAB_DIR, "scales_all_pairs.csv")); fwrite(long, file.path(TAB_DIR, "scales_long.csv"))
fwrite(FW, file.path(TAB_DIR, "scales_familywise.csv")); fwrite(CNT, file.path(TAB_DIR, "scales_counts.csv"))
fwrite(HITS, file.path(TAB_DIR, "scales_hits.csv"))
saveRDS(list(S = S, long = long, FW = FW, CNT = CNT, HITS = HITS, null_free = null_free, null_size = null_size), file.path(RDS_DIR, "scales.rds"))
print(FW); print(CNT)
