# ==============================================================================
# 05_residuals.R  -- residuals for the graphical diagnostics (complements the Shapiro-Wilk / Bartlett tests of 02)
#   (a) normal Q-Q data: standardized conditional residuals of the 16 Q1 models per response, and of the Q2
#       models of xylose and mannose, with a pointwise 95% envelope from 2000 simulated normal samples (n = 43)
#   (b) residuals by soil history x root-size group, and the ratio of the largest to the smallest group SD
# Models as in 02: Q1 y ~ x + system*rootsize + (1 | root_sample); Q2 y ~ x*system + system*rootsize + (1 | root_sample).
# Manuscript: Fig. S2 (drawn in 12_figures.R); Table S5 (with model_checks.csv from 02)
# Inputs : results/rds/data.rds
# Outputs: results/tables/residual_group_sd.csv, results/rds/residuals.rds
# ==============================================================================

ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
source(file.path(ROOT, "functions", "00_setup.R"))
suppressMessages({ library(lme4) })

inp <- load_data(); d <- inp$data; MAIN <- inp$main_traits
lmr <- function(f, dat) suppressMessages(lmer(f, data = dat, REML = TRUE))
grp <- factor(paste0(substr(d$system, 1, 2), "-", substr(d$rootsize, 1, 1)), c("Pr-C", "Pr-F", "Sw-C", "Sw-F"))   # soil - root size
FOCUS <- c("xylose", "mannose")

res <- rbindlist(lapply(RESPONSES, function(r) rbindlist(lapply(MAIN, function(tr) {
  dd <- data.table(y = d[[r]], x = as.numeric(scale(d[[tr]])), system = d$system, rootsize = d$rootsize, root_sample = d$root_sample)
  out <- data.table(response = r, trait = tr, model = "Q1", group = grp, e = residuals(lmr(y ~ x + system * rootsize + (1 | root_sample), dd)))
  if (tr %in% FOCUS) out <- rbind(out, data.table(response = r, trait = tr, model = "Q2", group = grp,
    e = residuals(lmr(y ~ x * system + system * rootsize + (1 | root_sample), dd))))
  out }))))
res[, z := (e - mean(e)) / sd(e), by = .(response, trait, model)]
res[, theo := qnorm(ppoints(.N))[rank(z, ties.method = "first")], by = .(response, trait, model)]

set.seed(2026); n <- nrow(d)
sims <- apply(replicate(2000, sort(as.numeric(scale(rnorm(n))))), 1, quantile, c(0.025, 0.975))
env <- data.table(theo = qnorm(ppoints(n)), lo = sims[1, ], hi = sims[2, ])

gsd <- res[model == "Q1", .(sd = sd(e)), by = .(response, trait, group)][, .(sd_ratio = max(sd) / min(sd)), by = .(response, trait)]
fwrite(gsd, file.path(TAB_DIR, "residual_group_sd.csv"))
lab_sd <- gsd[, .(sd_ratio = median(sd_ratio)), by = response][, resp := factor(RESP_LAB[response], RESP_LAB[RESPONSES])]
res[, `:=`(resp = factor(RESP_LAB[response], RESP_LAB[RESPONSES]),
           line = fifelse(model == "Q2", paste0(TRAIT_LAB[trait], " (Q2 model)"), "Q1 models, 16 traits"))]

saveRDS(list(res = res, env = env, lab_sd = lab_sd), file.path(RDS_DIR, "residuals.rds"))
