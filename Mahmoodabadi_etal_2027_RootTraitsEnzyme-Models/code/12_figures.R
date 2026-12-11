# ==============================================================================
# 12_figures.R  -- all figures of the paper, redrawn from the saved results (no model is refitted)
#   Fig. 1  trait effects within soil history and root size (Q1)                      <- 02
#   Fig. 2  trait x soil-history interactions; cell-wall slopes per soil; xylose and
#           mannose scatter (lines: descriptive OLS fits per soil x root size)         <- 02, 03
#   Fig. 3  trait x root-size interactions (Q3)                                       <- 02
#   Fig. 4  associations with fine and coarse roots together (a) and all incubations
#           together (b)                                                              <- 07
#   Fig. 5  leave-one-genotype-out performance                                        <- 11 (08-10)
#   Fig. S1 correlations among the 22 traits; Fig. S2 residual diagnostics; Fig. S3 PCA of the 16 traits;
#   Fig. S4 permutation null distributions of the LOGO R2
# Inputs : results/rds/*.rds, results/tables/ml_*.csv, ML permutation scores (results/ml or datasets/ml_results)
# Outputs: figures/*.pdf and *.png
# ==============================================================================

suppressPackageStartupMessages({ library(ggrepel); library(ggdendro) })

ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
source(file.path(ROOT, "functions", "00_setup.R"))
inp <- load_data(); d <- inp$data; MAIN <- inp$main_traits; NT <- length(MAIN) * length(RESPONSES)
m <- readRDS(file.path(RDS_DIR, "models.rds")); rb <- readRDS(file.path(RDS_DIR, "q2_robustness.rds"))
MLRES <- ml_results_dir()
size_lab <- function(x) factor(sub("_roots", " roots", x), levels = c("Coarse roots", "Fine roots"))
mark_of <- function(q, p) fifelse(q < Q_SUPPORTED, "●", fifelse(q < Q_SUGGESTIVE, "○", fifelse(p < 0.05, "·", "")))
GRP <- c("Morphology", "Root chemistry", "Cell-wall chemistry")
GRP_LAB <- c(Morphology = "Morphology", `Root chemistry` = "Root\nchemistry", `Cell-wall chemistry` = "Cell-wall\nchemistry")
tlev <- rev(TRAITS[TRAITS %in% MAIN])
prep <- function(x) copy(x)[, `:=`(trait_f = factor(TRAIT_LAB[trait], levels = TRAIT_LAB[tlev]),
  resp_f = factor(RESP_LAB[response], levels = RESP_LAB[RESPONSES]), group_f = factor(TRAIT_GROUP[trait], levels = GRP))][]

# trait x response heatmap (Figs. 1-3): groups as horizontal strips on the right, colour scale symmetric around 0
heat <- function(x, lim, legend, caption = NULL) {
  ggplot(x, aes(resp_f, trait_f, fill = pmax(pmin(val, lim), -lim))) + geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = mark), size = 4.5, vjust = 0.75) +
    facet_grid(group_f ~ ., scales = "free_y", space = "free_y", labeller = as_labeller(GRP_LAB)) +
    scale_div(lim, legend) + scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL, caption = caption) + theme_pub() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1), strip.text.y = element_text(angle = 0, hjust = 0),
          legend.position = "right", legend.key.height = unit(22, "pt"))
}
leg_marks <- function(extra = "") paste0(extra, "● q < 0.05   ○ q < 0.10 (false discovery rate over ", NT, " tests)   · unadjusted p < 0.05")

# ---------- Fig. 1: trait effects within soil history and root size (Q1) ----------
q1 <- prep(m$q1[in_main == TRUE])[, `:=`(val = slope_sd, mark = mark_of(q, p))]
p1 <- heat(q1, max(abs(q1$val)), "Slope\n(SD of response\nper SD of trait)", leg_marks())
save_pub(p1, "Fig1_trait_effects", 7.2, 6.4)

# ---------- Fig. 2: trait x soil history (Q2) ----------
q2 <- m$q2[in_main == TRUE]
q2i <- prep(unique(q2[, .(response, trait, t_int, q_int, p_int)]))[, `:=`(val = -t_int, mark = mark_of(q_int, p_int))]
p2a <- heat(q2i, max(abs(q2i$val)), "Interaction t\n(+ = steeper\nin prairie)", leg_marks()) +
  labs(title = "Trait × soil-history interaction") + theme(plot.caption = element_text(size = TXT - 2))
cw <- prep(q2[response %in% rb$focus_responses & trait %in% CELLWALL])
p2b <- ggplot(cw, aes(slope, trait_f, colour = level)) + geom_vline(xintercept = 0, colour = PAL$ref, linewidth = 0.3) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), size = 0.3, shape = 16) +
  facet_wrap(~ resp_f, scales = "free_x") + scale_colour_manual(values = PAL$soil, name = "Soil history") +
  labs(x = "Slope per SD of trait (nmol g⁻¹ soil h⁻¹) ± 95% CI", y = NULL, title = "Cell-wall traits: slopes in each soil") + theme_pub() +
  theme(legend.position = "none")   # soil legend shown once, under c
sc <- rbindlist(lapply(rb$focus_responses, function(r) rbindlist(lapply(rb$focus_traits, function(tr)
  data.table(response = r, trait = tr, x = d[[tr]], y = d[[r]], system = d$system, size = size_lab(d$rootsize))))))
sc[, `:=`(resp_f = factor(RESP_LAB[response], levels = RESP_LAB[RESPONSES]),
          trait_f = factor(paste(TRAIT_LAB[trait], "(µg mg⁻¹)"), levels = paste(TRAIT_LAB[rb$focus_traits], "(µg mg⁻¹)")))]
p2c <- ggplot(sc, aes(x, y, colour = system)) + geom_point(aes(shape = size), size = 1.6) +
  geom_smooth(aes(group = interaction(system, size), linetype = size), method = "lm", se = FALSE, formula = y ~ x, linewidth = 0.6) +
  facet_grid(resp_f ~ trait_f, scales = "free", switch = "x") +
  scale_colour_manual(values = PAL$soil, name = "Soil history") +
  scale_shape_manual(values = PAL$size_shape, name = "Root size") + scale_linetype_manual(values = PAL$size_line, name = "Root size") +
  labs(x = NULL, y = "Activity (nmol g⁻¹ soil h⁻¹)", title = "Same roots, opposite responses in the two soils") + theme_pub() +
  theme(strip.placement = "outside", strip.text.x = element_text(face = "bold", size = TXT - 1), legend.box = "vertical",
        legend.spacing.y = unit(1, "pt"), legend.key.width = unit(24, "pt")) +
  guides(colour = guide_legend(order = 1, override.aes = list(linetype = "blank", size = 2)),
         shape = guide_legend(order = 2, override.aes = list(colour = "black")), linetype = guide_legend(order = 2))
p2 <- (p2a | (p2b / p2c + plot_layout(heights = c(1, 1.35)))) + plot_layout(widths = c(1, 1.2)) + tags_pub()
save_pub(p2, "Fig2_trait_x_soil_history", 12.5, 9.5)

# ---------- Fig. 3: trait x root size (Q3) ----------
q3i <- prep(unique(m$q3[in_main == TRUE, .(response, trait, t_int, q_int, p_int, low_info)]))[, `:=`(val = -t_int, mark = mark_of(q_int, p_int))]
q3i[low_info == TRUE, mark := ""]
p3 <- heat(q3i, max(abs(q3i$val)), "Interaction t\n(+ = steeper in\ncoarse roots)", leg_marks("grey: little variation within a root-size class\n")) +
  geom_tile(data = q3i[low_info == TRUE], fill = "grey85", colour = "white", linewidth = 0.4)
save_pub(p3, "Fig3_trait_x_root_size", 7.2, 6.6)

# ---------- Fig. 4: associations with the root sizes pooled (07_multiscale.R, levels B and C) ----------
CAP <- 1
SCL <- c(B = "a   Fine and coarse roots together\n(within each soil)", C = "b   All incubations together\n")   # panel letters for the text

long <- readRDS(file.path(RDS_DIR, "scales.rds"))$long
pl <- copy(long)[scale %in% names(SCL)]
stopifnot(nrow(pl) == 2 * length(MAIN) * length(RESPONSES))
pl[, `:=`(level = factor(SCL[scale], levels = SCL), trait_f = factor(TRAIT_LAB[trait], levels = TRAIT_LAB[tlev]),
          group_f = factor(TRAIT_GROUP[trait], levels = GRP), resp_f = factor(RESP_LAB[response], levels = RESP_LAB[RESPONSES]),
          fill = pmax(pmin(slope_sd, CAP), -CAP), mark = mark_of(q, p))]

p4 <- ggplot(pl, aes(resp_f, trait_f, fill = fill)) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = mark), size = 4, vjust = 0.75) +
  facet_grid(group_f ~ level, scales = "free_y", space = "free_y", labeller = labeller(group_f = GRP_LAB)) +
  scale_div(CAP, "Slope\n(SD of response\nper SD of trait)") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, caption = paste0("● q < 0.05   ○ q < 0.10   · unadjusted p < 0.05\nfalse discovery rate within each panel over ",
                                            length(MAIN) * length(RESPONSES), " tests; colours capped at ±", CAP, " SD")) +
  theme_pub() + theme(axis.text.x = element_text(angle = 40, hjust = 1), strip.text.y = element_text(angle = 0, hjust = 0),
                      legend.position = "right", legend.key.height = unit(22, "pt"), panel.spacing = unit(6, "pt"))
save_pub(p4, "Fig4_trait_associations_pooled", 9, 6.4)

# ---------- Fig. 5 and Fig. S4: machine learning (tables from 11_ml_summary.R) ----------
mt <- function(n) fread(file.path(TAB_DIR, paste0("ml_", n, ".csv")))
perf <- mt("performance_seed_mean"); fold <- mt("performance_per_genotype"); tab <- mt("summary_table")
RL <- function(x) factor(RESP_LAB[x], levels = RESP_LAB[tab$response])
mods <- c(featureless = "Featureless", factors_lm = "Soil history + root size (LM)", glmnet = "Elastic net", ranger = "Random forest", tabpfn = "TabPFN-3.5")
hd <- perf[set == "full" & learner %in% names(mods)][, `:=`(model = factor(mods[learner], levels = mods), resp = RL(response))]
hd[, resp := factor(resp, levels = rev(levels(resp)))]
p5a <- ggplot(hd, aes(model, resp, fill = pmax(pmin(rsq, 1), -1))) + geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", rsq)), size = 3.2) + scale_div(1, expression(R^2)) +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL, title = "All predictors (mean of 5 seeds)") + theme_pub() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "right", legend.key.height = unit(18, "pt"))
fs_lab <- c("Soil history + root size (LM)", "Root traits only (best)", "All predictors (best EN/RF)", "TabPFN-3.5")
fs_col <- setNames(c(PAL$model[["Soil history + root size (LM)"]], PAL$traits_only, PAL$model[["Random forest"]], PAL$model[["TabPFN-3.5"]]), fs_lab)
best_tr <- perf[set == "traits" & learner %in% c("glmnet", "ranger")][order(response, -rsq)][, .SD[1], by = response]
fb <- rbind(fold[set == "full" & learner == "factors_lm", .(response, genotype, rsq, model = fs_lab[1])],
            merge(fold[set == "traits"], best_tr[, .(response, learner)], by = c("response", "learner"))[, .(response, genotype, rsq, model = fs_lab[2])],
            merge(fold[set == "full"], tab[, .(response, learner = best_interpretable)], by = c("response", "learner"))[, .(response, genotype, rsq, model = fs_lab[3])],
            fold[set == "full" & learner == "tabpfn", .(response, genotype, rsq, model = fs_lab[4])])
fb[, `:=`(model = factor(model, levels = fs_lab), resp = RL(response))]
fbm <- fb[, .(rsq = mean(rsq)), by = .(resp, model)]
stars <- rbind(tab[p_strata_best < 0.05, .(response, model = fs_lab[3])], tab[p_strata_tabpfn < 0.05, .(response, model = fs_lab[4])])
stars[, `:=`(resp = RL(response), model = factor(model, levels = fs_lab))][, x := as.integer(resp) + c(-0.3, -0.1, 0.1, 0.3)[as.integer(model)]]
p5b <- ggplot(fb, aes(resp, pmax(pmin(rsq, 1), -1), colour = model)) + geom_hline(yintercept = 0, colour = PAL$ref, linewidth = 0.3) +
  geom_point(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.8, seed = 1), size = 1.2, alpha = 0.45, show.legend = FALSE) +
  geom_point(data = fbm, aes(y = pmax(rsq, -1), shape = model), position = position_dodge(0.8), size = 3) +
  geom_text(data = stars, aes(x = x, y = 0.97, label = "*", colour = model), inherit.aes = FALSE, size = 7, show.legend = FALSE) +
  scale_colour_manual(values = fs_col, name = NULL) + scale_shape_manual(values = c(18, 17, 16, 15), name = NULL) +
  coord_cartesian(ylim = c(-1.45, 1.02)) + scale_y_continuous(breaks = seq(-1, 1, 0.5)) +
  labs(x = NULL, y = expression(LOGO~R^2), title = "Feature sets (per held-out genotype)") + theme_pub() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "inside", legend.position.inside = c(0.01, 0.01),
        legend.justification = c(0, 0), legend.background = element_rect(fill = "white", colour = "grey70", linewidth = 0.3)) +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
save_pub((p5a | p5b) + plot_layout(widths = c(1, 1.2)) + tags_pub(), "Fig5_ML_TabPFN_benchmark", 12, 4.9)

rd_perm <- function(pat) rbindlist(lapply(list.files(MLRES, pattern = pat, full.names = TRUE), readRDS))
perm <- rbind(rd_perm("^perm_tuned_.*\\.rds$"), rd_perm("^perm_tabpfn_.*\\.rds$"))[learner == "regr.tabpfn", learner := "tabpfn"][]
obs <- rbind(perf[set == "full", .(response, learner, null = "full_free", obs = rsq)], perf[set == "full", .(response, learner, null = "full_strata", obs = rsq)],
             perf[set == "delta", .(response, learner, null = "delta_strata", obs = rsq)])
nl_lab <- c(full_free = "All predictors,\nfree permutation", full_strata = "All predictors, within\nsoil history × root size",
            delta_strata = "Control-referenced,\nwithin root size")
pn <- merge(perm, obs, by = c("response", "learner", "null"))[, `:=`(resp = RL(response), null = factor(nl_lab[null], levels = nl_lab),
                                                                    model = factor(mods[learner], levels = mods))]
pS5 <- ggplot(pn, aes(pmax(rsq, -1.5), fill = model)) + geom_histogram(bins = 30, alpha = 0.6, position = "identity") +
  geom_vline(data = unique(pn[, .(resp, null, model, obs)]), aes(xintercept = obs, colour = model), linewidth = 0.7) +
  facet_grid(resp ~ null, scales = "free_y") +
  scale_fill_manual(values = PAL$model, name = NULL, drop = TRUE) + scale_colour_manual(values = PAL$model, name = NULL, drop = TRUE) +
  labs(x = expression(LOGO~R^2~"under the null (vertical line = observed)"), y = "Permutations") + theme_pub() +
  theme(strip.text.y = element_text(angle = 0, hjust = 0))
save_pub(pS5, "FigS4_ML_permutation", 9.5, 10.5)

# ---------- Fig. S1: correlations among the 22 traits ----------
cm <- cor(d[, TRAITS, with = FALSE]); hc <- hclust(as.dist(1 - abs(cm))); o <- hc$order
cl <- as.data.table(as.table(cm[o, o])); setnames(cl, c("a", "b", "r"))
lv <- TRAIT_LAB[TRAITS[o]]; cl[, `:=`(a = factor(TRAIT_LAB[as.character(a)], levels = lv), b = factor(TRAIT_LAB[as.character(b)], levels = lv))]
face <- ifelse(TRAITS[o] %in% MAIN, "bold", "plain")
dd <- ggdendro::dendro_data(as.dendrogram(hc))
pDen <- ggplot(ggdendro::segment(dd)) + geom_segment(aes(x = x, y = y, xend = xend, yend = yend), linewidth = 0.4) +
  geom_hline(yintercept = 0.1, linetype = "dashed", colour = PAL$ref, linewidth = 0.4) +
  scale_x_continuous(limits = c(0.5, length(o) + 0.5), expand = c(0, 0)) + scale_y_continuous(expand = expansion(mult = c(0, 0.03))) +
  labs(x = NULL, y = "1 − |r|") + theme_pub() +
  theme(panel.border = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.y = element_line(linewidth = 0.3))
pHeat <- ggplot(cl, aes(a, b, fill = r)) + geom_tile(colour = "white") + geom_text(aes(label = ifelse(abs(r) >= 0.9, "×", "")), size = 3) +
  scale_div(1, "Pearson r") + scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) + theme_pub() +
  theme(axis.text.x = element_text(angle = 50, hjust = 1, face = face), axis.text.y = element_text(face = face), legend.position = "right",
        legend.key.height = unit(22, "pt"))
pS1 <- wrap_plots(pDen, pHeat, ncol = 1, heights = c(1, 5), guides = "collect") +
  plot_annotation(caption = "bold: traits of the decorrelated (main) set; ×: |r| ≥ 0.90; dashed line: |r| = 0.90 cut",
                  theme = theme(plot.caption = element_text(hjust = 0, size = TXT - 1)))
save_pub(pS1, "FigS1_trait_correlations", 7.5, 8)

# ---------- Fig. S2: residual diagnostics (05_residuals.R) ----------
rs <- readRDS(file.path(RDS_DIR, "residuals.rds")); res <- rs$res
lcol <- c("Q1 models, 16 traits" = "grey60", setNames(PAL$focus, paste0(names(PAL$focus), " (Q2 model)")))
res[, line := factor(line, levels = names(lcol))]
pRa <- ggplot(res, aes(theo, z)) + geom_ribbon(data = rs$env, aes(theo, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey88") +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.3) +
  geom_line(data = res[model == "Q1"], aes(group = trait, colour = line), linewidth = 0.3, alpha = 0.6) +
  geom_line(data = res[model == "Q2"], aes(group = trait, colour = line), linewidth = 0.7) +
  facet_wrap(~ resp, ncol = 4) + scale_colour_manual(values = lcol, name = NULL) +
  labs(x = "Theoretical normal quantile", y = "Standardized residual") + theme_pub()
pRb <- ggplot(res, aes(group, z)) + geom_boxplot(data = res[model == "Q1"], outlier.shape = NA, fill = "grey95", colour = "grey55", width = 0.6) +
  geom_point(data = res[model == "Q2"], aes(colour = line), position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.5, seed = 1),
             size = 0.8, alpha = 0.85, show.legend = FALSE) +
  geom_text(data = rs$lab_sd, aes(x = Inf, y = -Inf, label = sprintf("SD ratio %.1f", sd_ratio)), inherit.aes = FALSE, hjust = 1.1, vjust = -0.5, size = 3) +
  facet_wrap(~ resp, ncol = 4) + scale_colour_manual(values = lcol, name = NULL, drop = FALSE) +
  labs(x = "Soil history - root size group", y = "Standardized residual") + theme_pub()
save_pub((pRa / pRb) + tags_pub() + plot_layout(guides = "collect") & theme(legend.position = "bottom"), "FigS2_residuals", 9, 9.5)

# ---------- Fig. S3: trait-space PCA (04_pca.R) ----------
pc <- readRDS(file.path(RDS_DIR, "pca.rds")); pa <- pc$pa; vt <- pc$var_tab
scp <- data.table(PC1 = pa$x[, 1], PC2 = pa$x[, 2], system = d$system, size = size_lab(d$rootsize))
ar <- data.table(trait = TRAIT_LAB[rownames(pa$rotation)], x = pa$rotation[, 1] * 4, y = pa$rotation[, 2] * 4)
pPa <- ggplot(scp, aes(PC1, PC2)) + geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_segment(data = ar, aes(0, 0, xend = x, yend = y), colour = PAL$ref, linewidth = 0.3, arrow = arrow(length = unit(0.1, "cm"))) +
  ggrepel::geom_text_repel(data = ar, aes(x * 1.08, y * 1.08, label = trait), size = 2.9, colour = "grey20", min.segment.length = Inf, seed = 1) +
  geom_point(aes(colour = system, shape = size), size = 2) + scale_colour_manual(values = PAL$soil, name = "Soil history") +
  scale_shape_manual(values = PAL$size_shape, name = "Root size") +
  labs(x = sprintf("PC1 (%.0f%%)", 100 * vt$var_explained[1]), y = sprintf("PC2 (%.0f%%)", 100 * vt$var_explained[2]), title = "Trait-space PCA (16 traits)") +
  theme_pub()
pPb <- ggplot(vt[1:8], aes(factor(component, levels = component), var_explained * 100)) + geom_col(fill = PAL$neutral, width = 0.7) +
  geom_hline(yintercept = 100 / nrow(vt), linetype = "dashed", colour = PAL$ref) + labs(x = NULL, y = "Variance explained (%)", title = "Scree") +
  theme_pub() + theme(axis.text.x = element_text(angle = 35, hjust = 1))
save_pub(pPa + pPb + plot_layout(widths = c(2.3, 1)) + tags_pub(), "FigS3_PCA_traits", 10, 5.2)

cat("figures written to", FIG_DIR, "\n")
