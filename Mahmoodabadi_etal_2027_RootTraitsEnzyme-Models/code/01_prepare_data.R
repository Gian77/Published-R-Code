# ==============================================================================
# 01_prepare_data.R  -- analysis dataset, root samples, decorrelated trait set
#   * 43 complete-case root-amended incubations (no imputation); no-root controls kept apart
#   * root_sample: one id per root chemistry profile. The same root material was incubated in
#     both soils, so this pairing enters the mixed models as a random effect (22 root samples,
#     21 incubated in both soils)
#   * control-referenced responses (response minus the mean of the no-root controls of the same
#     soil history x root-size experiment), used only in the supplementary machine-learning analysis
#   * decorrelated trait set: caret::findCorrelation(|r| > 0.9) on the 21 traits measured in the
#     earlier study, plus MLG = the 16 traits of the main analyses
#   * check of the eco-enzymatic vector indices against their definition (Moorhead et al., 2016)
# Inputs : datasets/sorghum_roots.csv
# Outputs: results/rds/data.rds (mixed models), results/rds/ml_data.rds (machine learning)
# ==============================================================================

ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
source(file.path(ROOT, "functions", "00_setup.R"))
suppressPackageStartupMessages(library(caret))

raw <- fread(RAW_FILE)
map <- c(Root_Length_mm = "root_length_mm", Average_Root_Diameter_mm = "average_root_diameter_mm",
  Root_Volume_mm3 = "root_volume_mm3", Root_Surface_Area_mm2 = "root_surface_area_mm2",
  Root_Tissue_Density_RTD_gcm3 = "root_tissue_density_rtd_gcm3", Specific_Root_Length_SRL_mg = "specific_root_length_srl_mg",
  Rhamnose = "rhamnose", Fucose = "fucose", Arabinose = "arabinose", Xylose = "xylose", Mannose = "mannose",
  Galactose = "galactose", N.Glucose = "n_glucose", Crystalline_Cellulose = "crystalline_cellulose",
  Carbon = "carbon", Nitrogen = "nitrogen", Soluble_Glucose = "soluble_glucose", Soluble_Sucrose = "soluble_sucrose",
  Soluble_Sugars = "soluble_sugars", Starch = "starch", Lignin = "lignin", MLG = "mlg",
  B.Glucosidase = "b_glucosidase", Chitinase = "chitinase", Xylanase = "xylanase",
  Cellobiohydrolase = "cellobiohydrolase", Phosphatase = "phosphatase",
  Vector_Length = "vector_length", Vector_Angle = "vector_angle")
d <- raw[, c("Genotype", "Rootsize", "System", "Rep", names(map)), with = FALSE]
setnames(d, c("Genotype", "Rootsize", "System", "Rep", names(map)), c("genotype", "rootsize", "system", "rep", unname(map)))
ctl <- d[genotype == "Ctl"]; d <- d[genotype != "Ctl"]
v21 <- setdiff(TRAITS, "mlg")
d <- d[complete.cases(d[, c(v21, RESPONSES), with = FALSE])]          # complete cases, no imputation
stopifnot(nrow(d) == 43, !anyNA(d$mlg))

# ---- vector length and angle: x = BG/(BG + AP), y = BG/(BG + NAG) ----
vx <- d$b_glucosidase / (d$b_glucosidase + d$phosphatase); vy <- d$b_glucosidase / (d$b_glucosidase + d$chitinase)
stopifnot(max(abs(sqrt(vx^2 + vy^2) - d$vector_length)) < 1e-3, max(abs(atan2(vy, vx) * 180 / pi - d$vector_angle)) < 1e-2)

# ---- root_sample: chemistry is measured once per root sample and shared by the two soil incubations ----
chem_cols <- c(setdiff(ROOTCHEM, "mlg"), CELLWALL)
d[, root_sample := as.integer(factor(do.call(paste, c(.SD, sep = "|")))), .SDcols = chem_cols]
pairs <- d[, .(n_soils = uniqueN(system), genotypes = uniqueN(genotype), sizes = uniqueN(rootsize)), by = root_sample]
stopifnot(uniqueN(d$root_sample) == 22, sum(pairs$n_soils == 2) == 21, all(pairs$genotypes == 1), all(pairs$sizes == 1))
d[, `:=`(genotype = factor(genotype), rootsize = factor(rootsize), system = factor(system), root_sample = factor(root_sample))]

# ---- control-referenced responses ----
ctl_means <- ctl[, lapply(.SD, mean), by = .(rootsize, system), .SDcols = RESPONSES]
ref <- ctl_means[d[, .(rootsize, system)], on = .(rootsize, system)]
for (r in RESPONSES) d[, (paste0("delta_", r)) := get(r) - ref[[r]]]

# ---- decorrelated trait set: |r| > 0.9 screening of the 21 traits (trait matrix only, no responses), + MLG ----
t21 <- c(MORPH, CELLWALL, setdiff(ROOTCHEM, "mlg"))                    # column order used for the screening
dropped <- t21[caret::findCorrelation(cor(d[, t21, with = FALSE]), cutoff = 0.9, names = FALSE)]
kept <- setdiff(t21, dropped)
main_traits <- c(kept, "mlg")
stopifnot(length(main_traits) == 16)
cat("Dropped at |r| > 0.9:", paste(dropped, collapse = ", "), "\nMain set (16):", paste(main_traits, collapse = ", "), "\n")

saveRDS(list(data = d, ctl = ctl, ctl_means = ctl_means, main_traits = main_traits, dropped = dropped),
        file.path(RDS_DIR, "data.rds"))

# ---- machine-learning input: 16 traits + soil history + root size (genotype defines the folds) ----
dm <- copy(d)[, root_sample := NULL]
saveRDS(list(data = dm, traits = TRAITS, kept = main_traits, dropped = dropped,
             features_full = c(main_traits, "system", "rootsize"), features_traits = main_traits,
             features_delta = c(main_traits, "rootsize"), ctl_means = ctl_means),
        file.path(RDS_DIR, "ml_data.rds"))

cat(sprintf("%d incubations from %d root samples (%d in both soils); %d no-root controls.\n",
            nrow(d), uniqueN(d$root_sample), sum(pairs$n_soils == 2), nrow(ctl)))
print(d[, .(incubations = .N, root_samples = uniqueN(root_sample)), by = .(genotype, rootsize)][order(genotype, rootsize)])
