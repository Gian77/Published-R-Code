# ==============================================================================
# 00_setup.R  -- paths, constants, labels and the figure style
# Root traits x soil enzymes in bioenergy sorghum (Mahmoodabadi et al.).
# Sourced by every numbered script in code/. Run order: see code/run_all.R.
# ==============================================================================

options(scipen = 999)
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

# ------------------------------------------------------------------ paths ----
# Every path is derived from the paper directory (the folder holding code/,
# functions/ and datasets/), so a fresh clone runs with no editing:
#
#     Rscript code/02_trait_models.R      # from anywhere -- ROOT comes from --file=
#
# Each script in code/ defines ROOT before sourcing this file. When this file is
# sourced on its own (line by line in an IDE, say), set ROOTENZ_PROJ_DIR or make
# the paper directory the working directory.
PROJ_DIR <- local({
  if (exists("ROOT") && is.character(ROOT) && nzchar(ROOT[1]))
    return(normalizePath(ROOT[1], mustWork = FALSE))
  env <- Sys.getenv("ROOTENZ_PROJ_DIR", "")
  if (nzchar(env)) return(normalizePath(env, mustWork = FALSE))
  normalizePath(getwd(), mustWork = FALSE)
})
if (!dir.exists(file.path(PROJ_DIR, "datasets")))
  stop("Cannot find the paper directory: ", PROJ_DIR,
       "\nRun the scripts as 'Rscript code/<script>.R', set the working directory",
       "\nto the folder containing code/ and datasets/, or export ROOTENZ_PROJ_DIR=/path.")

DATA_DIR <- file.path(PROJ_DIR, "datasets")                 # shipped with the code
RAW_FILE <- file.path(DATA_DIR, "sorghum_roots.csv")        # the raw data
RES_DIR  <- file.path(PROJ_DIR, "results")                  # generated
TAB_DIR  <- file.path(RES_DIR, "tables")                    # result tables (CSV)
RDS_DIR  <- file.path(RES_DIR, "rds")                       # intermediate R objects
ML_DIR   <- file.path(RES_DIR, "ml")                        # machine-learning scores (fresh runs)
FIG_DIR  <- file.path(PROJ_DIR, "figures")                  # figures (PDF + PNG)
for (d in c(TAB_DIR, RDS_DIR, ML_DIR, FIG_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# Machine-learning scores: a fresh run of 08-10 writes them under results/ml,
# otherwise the copies shipped in datasets/ml_results are used, so 11 and 12 can
# rebuild Table 2, Fig. 5 and Fig. S4 without refitting (the permutations are slow).
ml_results_dir <- function() {
  need <- c("benchmark_scores.rds", "tabpfn_scores.rds")
  if (all(file.exists(file.path(ML_DIR, need))) && length(list.files(ML_DIR, "^perm_"))) ML_DIR
  else file.path(DATA_DIR, "ml_results")
}

# -------------------------------------------------------------- constants ----
RESPONSES <- c("b_glucosidase", "chitinase", "xylanase", "cellobiohydrolase", "phosphatase",
               "vector_length", "vector_angle")
ENZYMES   <- RESPONSES[1:5]

# trait groups: morphology / root chemistry / cell-wall chemistry (22 measured traits)
MORPH    <- c("root_length_mm", "average_root_diameter_mm", "root_volume_mm3", "root_surface_area_mm2",
              "root_tissue_density_rtd_gcm3", "specific_root_length_srl_mg")
ROOTCHEM <- c("carbon", "nitrogen", "soluble_glucose", "soluble_sucrose", "soluble_sugars", "starch", "lignin", "mlg")
CELLWALL <- c("rhamnose", "fucose", "arabinose", "xylose", "mannose", "galactose", "n_glucose", "crystalline_cellulose")
TRAITS   <- c(MORPH, ROOTCHEM, CELLWALL)
TRAIT_GROUP <- setNames(rep(c("Morphology", "Root chemistry", "Cell-wall chemistry"),
                            c(length(MORPH), length(ROOTCHEM), length(CELLWALL))), TRAITS)

# decision thresholds (fixed before the analysis): BH-FDR within each question
Q_SUPPORTED  <- 0.05
Q_SUGGESTIVE <- 0.10
LOW_INFO_SD  <- 0.5    # Q3: within-size SD / overall SD below this = little information within a root size

load_data <- function() readRDS(file.path(RDS_DIR, "data.rds"))   # written by 01_prepare_data.R

# ----------------------------------------------------------------- labels ----
RESP_LAB <- c(b_glucosidase = "β-Glucosidase", chitinase = "Chitinase", xylanase = "Xylanase",
              cellobiohydrolase = "Cellobiohydrolase", phosphatase = "Acid phosphatase",
              vector_length = "Vector length", vector_angle = "Vector angle")
TRAIT_LAB <- c(root_length_mm = "Root length", average_root_diameter_mm = "Root diameter",
               root_volume_mm3 = "Root volume", root_surface_area_mm2 = "Root surface area",
               root_tissue_density_rtd_gcm3 = "Root tissue density", specific_root_length_srl_mg = "Specific root length",
               carbon = "Total C", nitrogen = "Total N", soluble_glucose = "Soluble glucose",
               soluble_sucrose = "Soluble sucrose", soluble_sugars = "Soluble sugars", starch = "Starch",
               lignin = "Lignin", mlg = "MLG", rhamnose = "Rhamnose", fucose = "Fucose", arabinose = "Arabinose",
               xylose = "Xylose", mannose = "Mannose", galactose = "Galactose", n_glucose = "Neutral glucose",
               crystalline_cellulose = "Crystalline cellulose")

# ----------------------------------------------------------- figure style ----
# One palette for the whole paper (colour-blind safe; each colour has one meaning across figures):
#   soil history  Prairie green, Switchgrass orange
#   root size     shape (coarse = triangle, fine = circle) and line type (coarse = dashed, fine = solid), never colour
#   focus traits  Xylose purple, Mannose mustard
#   models        baselines in greys; elastic net light blue, random forest dark blue, TabPFN pink
#   slopes, t, r  diverging blue - white - red, always centred on 0 (symmetric limits)
TXT <- 10
PAL <- list(
  soil = c(Prairie = "#1B9E77", Switchgrass = "#D95F02"),
  size_shape = c("Coarse roots" = 17, "Fine roots" = 16),
  size_line = c("Coarse roots" = "dashed", "Fine roots" = "solid"),
  focus = c(Xylose = "#7570B3", Mannose = "#E6AB02"),
  model = c("Featureless" = "#BDBDBD", "Soil history + root size (LM)" = "#737373", "Elastic net" = "#56B4E9",
            "Random forest" = "#0072B2", "TabPFN-3.5" = "#CC79A7"),
  traits_only = "#A6761D",
  div = c(low = "#2166AC", mid = "white", high = "#B2182B"),
  neutral = "grey65", ref = "grey40", observed = "#B2182B")

theme_pub <- function(base = TXT) theme_bw(base_size = base) + theme(
  panel.grid = element_blank(),
  strip.background = element_blank(), strip.text = element_text(face = "bold", size = base),
  plot.tag = element_text(face = "bold", size = base + 3),
  plot.title = element_text(face = "bold", size = base, margin = margin(0, 0, 3, 0)),
  plot.caption = element_text(hjust = 0, size = base - 1),
  axis.text = element_text(size = base - 1), legend.text = element_text(size = base - 1), legend.title = element_text(size = base),
  legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0),
  legend.box.spacing = unit(3, "pt"), legend.key.size = unit(10, "pt"),
  panel.spacing = unit(4, "pt"), plot.margin = margin(3, 4, 3, 3))

scale_div <- function(lim, name, ...) scale_fill_gradient2(low = PAL$div[["low"]], mid = PAL$div[["mid"]], high = PAL$div[["high"]],
  midpoint = 0, limits = c(-lim, lim), name = name, ...)
tags_pub <- function(...) plot_annotation(tag_levels = "a", ...)

save_pub <- function(p, name, w, h) {
  ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf, bg = "white")
  # PNG with the base-R cairo device (not ragg), as used for the published figures; ragg renders text slightly differently
  ggsave(file.path(FIG_DIR, paste0(name, ".png")), p, width = w, height = h, dpi = 600, bg = "white",
         device = function(filename, ...) grDevices::png(filename, ..., units = "in", res = 600, type = "cairo"))
}
