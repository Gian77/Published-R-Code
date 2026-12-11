# ==============================================================================
# 15_functions_selected_rarefied.R -- RAREFIED-DATA REPLICATE of the Fig 5 stats
#   (13_fig_functions_selected.R), run as a sensitivity check: same selection
#   rules (tags A/D/M/R), same tests (KW + BH within tool, pairwise Wilcoxon
#   letters), but on the single even-depth rarefaction (physeq_*_rar.rds,
#   03_rarefy.R) instead of the decontaminated unrarefied counts (TSS).
#
#   PICRUSt2 is NOT rerun: the per-OTU KO predictions and 16S copy numbers
#   depend only on the OTU sequences. The per-sample normalised table is
#   recomputed exactly as PICRUSt2's metagenome_pipeline does it --
#   count / predicted 16S copies -- from the RAREFIED counts, restricted to the
#   OTUs PICRUSt2 kept (rows of seqtab_norm.tsv.gz, i.e. NSTI-filtered).
#
#   The MaAsLin3 columns (n_up/n_down, tag M) still come from the MaAsLin3 run
#   on unrarefied data (07_maaslin3.R) -- they are an annotation, not a test
#   recomputed here.
#
# Inputs : datasets/phyloseq/physeq_{fungi,prokaryote}_rar.rds
#          results/func_otu_annotation_{fungi,prokaryote}.csv (11_functional_traits.R)
#          datasets/picrust2/ (or a fresh results/picrust2/out/) (misc/run_picrust2.sh)
#          datasets/maaslin3_*/significant_results.tsv (07_maaslin3.R)
# Outputs: results/func_selected_{fungaltraits,faprotax,picrust2}_rarefied.csv
#          results/func_selected_comparison_rarefied.csv (original vs rarefied)
# ==============================================================================

# Locate the paper directory: this file is <ROOT>/code/<script>.R
ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
source(file.path(ROOT, "functions", "00_setup.R"))

TOP_N  <- 6      # A: most abundant
TOP_M  <- 5      # M: most MaAsLin3-significant OTUs
Q_SHOW <- 0.10   # D: KW BH q threshold for display

# ------------------------------------------------------------- helpers -------
geese_of <- function(ps) {
  meta <- as(sample_data(ps), "data.frame")
  setNames(factor(meta$Geese, levels = GEESE_LEVELS), rownames(meta))
}
rel_abund <- function(ps) { m <- comm_matrix(ps); 100 * m / rowSums(m) }

func_matrix <- function(ra, otu_func) {
  otu_func <- otu_func[match(colnames(ra), rownames(otu_func)), , drop = FALSE]
  otu_func[is.na(otu_func)] <- 0
  ra %*% as.matrix(otu_func)
}

maaslin_sig <- function(marker) {
  f <- file.path(maaslin_dir(marker), "significant_results.tsv")
  read.delim(f) %>% filter(metadata == "Geese", qval_joint <= 0.1) %>%
    group_by(feature) %>% slice_min(qval_joint, n = 1, with_ties = FALSE) %>% ungroup() %>%
    transmute(OTU_ID = feature, dir = ifelse(coef > 0, "up", "down"))
}

# identical to 13_fig_functions_selected.R::summarise_tool, except the output
# file name carries the _rarefied suffix
summarise_tool <- function(fm, geese, otu_func, sig, tool, requested = character(),
                           use_M = TRUE) {
  fm <- fm[, colSums(fm) > 0, drop = FALSE]
  fm <- fm[, order(!colnames(fm) %in% requested), drop = FALSE]
  key  <- apply(otu_func[, colnames(fm), drop = FALSE] > 0, 2, function(v) paste(which(v), collapse = ","))
  keep <- !duplicated(key)
  n_same <- table(key)[key[keep]] - 1
  fm <- fm[, keep, drop = FALSE]
  label_extra <- setNames(ifelse(n_same > 0, sprintf(" (+%d nested)", n_same), ""), colnames(fm))
  n_otus <- colSums(otu_func[, colnames(fm), drop = FALSE] > 0)
  long <- as.data.frame(fm) %>% rownames_to_column("SampleID") %>%
    pivot_longer(-SampleID, names_to = "Function", values_to = "value") %>%
    mutate(Geese = geese[SampleID])
  stats <- long %>% group_by(Function) %>%
    summarise(mean_all = mean(value),
              none = mean(value[Geese == "none"]), low = mean(value[Geese == "low"]),
              high = mean(value[Geese == "high"]),
              p = tryCatch(kruskal.test(value ~ Geese)$p.value, error = function(e) NA_real_),
              .groups = "drop") %>%
    mutate(q = p.adjust(p, "BH"))
  sig_fun <- stats$Function[!is.na(stats$q) & stats$q <= 0.05]
  lett <- vapply(stats$Function, function(f) {
    if (!f %in% sig_fun) return("")
    lt <- CompSampl(as.data.frame(long[long$Function == f, ]), formula(value ~ Geese))
    paste(lt[GEESE_LEVELS, "Letters"], collapse = " ")
  }, character(1))
  stats$letters <- lett[stats$Function]
  carriers <- otu_func[rownames(otu_func) %in% sig$OTU_ID, colnames(fm), drop = FALSE] > 0
  dirs <- sig$dir[match(rownames(carriers), sig$OTU_ID)]
  stats$n_up   <- colSums(carriers[dirs == "up",   , drop = FALSE])[stats$Function]
  stats$n_down <- colSums(carriers[dirs == "down", , drop = FALSE])[stats$Function]
  stats[is.na(stats$n_up), "n_up"] <- 0; stats[is.na(stats$n_down), "n_down"] <- 0
  stats$n_otus <- n_otus[stats$Function]
  stats <- stats %>% mutate(n_sig = n_up + n_down,
    tag_A = rank(-mean_all, ties.method = "first") <= TOP_N,
    tag_D = !is.na(q) & q <= Q_SHOW,
    tag_M = use_M & n_sig >= 2 & rank(-n_sig, ties.method = "first") <= TOP_M,
    tag_R = Function %in% requested,
    tags  = paste0(ifelse(tag_A, "A", ""), ifelse(tag_D, "D", ""),
                   ifelse(tag_M, "M", ""), ifelse(tag_R, "R", "")),
    Tool = tool,
    Label = paste0(Function, label_extra[Function]))
  write.csv(stats, file.path(TAB_DIR, sprintf("func_selected_%s_rarefied.csv", tolower(tool))),
            row.names = FALSE)
  stats %>% filter(tags != "")
}

# ------------------------------------------------------------ A FungalTraits --
ps_f  <- readRDS(file.path(PROC_DIR, "physeq_fungi_rar.rds"))
message(sprintf("[rar] fungi: %d taxa x %d samples, depth %s", ntaxa(ps_f), nsamples(ps_f),
                paste(unique(sample_sums(ps_f)), collapse = "/")))
ann_f <- read.csv(func_annotation_file("fungi"), check.names = FALSE)
life  <- ifelse(is.na(ann_f$primary_lifestyle), NA, gsub("_", " ", ann_f$primary_lifestyle))
lv    <- sort(unique(na.omit(life)))
of_f  <- sapply(lv, function(l) as.integer(life %in% l))
CURATED_F <- c("Arbuscular mycorrhizal", "Trunk-disease genera", "Black-foot genera")
of_f  <- cbind(of_f, sapply(CURATED_F, function(g) as.integer(ann_f[[g]] %in% c(TRUE, "TRUE"))))
colnames(of_f) <- paste0(toupper(substr(colnames(of_f), 1, 1)), substring(colnames(of_f), 2))
of_f  <- of_f[, !duplicated(colnames(of_f), fromLast = TRUE), drop = FALSE]
rownames(of_f) <- ann_f$OTU_ID
# restrict the annotation to the OTUs that survived rarefaction, so OTU counts
# and nested-group merging describe the rarefied dataset
of_f  <- of_f[rownames(of_f) %in% taxa_names(ps_f), , drop = FALSE]
sel_f <- summarise_tool(func_matrix(rel_abund(ps_f), of_f), geese_of(ps_f), of_f,
                        maaslin_sig("fungi"), "FungalTraits", requested = CURATED_F)

# -------------------------------------------------------------- B FAPROTAX ---
ps_p  <- readRDS(file.path(PROC_DIR, "physeq_prokaryote_rar.rds"))
message(sprintf("[rar] prokaryotes: %d taxa x %d samples, depth %s", ntaxa(ps_p), nsamples(ps_p),
                paste(unique(sample_sums(ps_p)), collapse = "/")))
ann_p <- read.csv(func_annotation_file("prokaryote"), check.names = FALSE)
tax_cols <- c("OTU_ID", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "FAPROTAX_any")
of_p  <- as.matrix(ann_p[, setdiff(names(ann_p), tax_cols)]); rownames(of_p) <- ann_p$OTU_ID
of_p  <- (of_p > 0) * 1L
of_p  <- of_p[, !colnames(of_p) %in% c("chemoheterotrophy", "aerobic_chemoheterotrophy"), drop = FALSE]
colnames(of_p) <- gsub("_", " ", colnames(of_p))
colnames(of_p) <- paste0(toupper(substr(colnames(of_p), 1, 1)), substring(colnames(of_p), 2))
of_p  <- of_p[rownames(of_p) %in% taxa_names(ps_p), , drop = FALSE]
REQ_P <- c("Nitrogen fixation", "Nitrification", "Ureolysis", "Denitrification")
sel_p <- summarise_tool(func_matrix(rel_abund(ps_p), of_p), geese_of(ps_p), of_p,
                        maaslin_sig("prokaryote"), "FAPROTAX", requested = REQ_P)

# -------------------------------------------------------------- C PICRUSt2 ---
pic <- picrust_dir()
read_ko <- function(f) {
  m <- read.delim(gzfile(f), row.names = 1, check.names = FALSE)
  colnames(m) <- sub("^ko:", "", colnames(m)); m
}
ko_otu <- read_ko(file.path(pic, "combined_KO_predicted.tsv.gz"))
MARKERS <- c(
  "nifH (N fixation)" = "K02588", "amoA (NH3 oxidation)" = "K10944", "hao (NH2OH oxidation)" = "K10535",
  "narG (NO3- reduction)" = "K00370", "napA (NO3- reduction)" = "K02567",
  "nirK (NO2- -> NO)" = "K00368", "nirS (NO2- -> NO)" = "K15864", "norB (NO -> N2O)" = "K04561",
  "nosZ (N2O -> N2)" = "K00376", "nrfA (DNRA)" = "K03385", "ureC (urea hydrolysis)" = "K01428",
  "phoD (org. P mineral.)" = "K01113", "phoA (org. P mineral.)" = "K01077",
  "appA (phytase)" = "K01093", "phnX (phosphonate)" = "K05306",
  "gcd (P solubilisation)" = "K00117", "pqqC (P solubilisation)" = "K06137",
  "ppk (polyP synthesis)" = "K00937", "pstS (Pi uptake)" = "K02040",
  "chiA (chitinase)" = "K01183", "bglX (beta-glucosidase)" = "K05349",
  "endoglucanase" = "K01179")
MARKERS <- MARKERS[MARKERS %in% colnames(ko_otu)]
of_k <- as.matrix(ko_otu[, MARKERS]); colnames(of_k) <- names(MARKERS)
of_k <- of_k[rownames(of_k) %in% taxa_names(ps_p), , drop = FALSE]

# rarefied seqtab_norm: rarefied count / predicted 16S copies, for the OTUs
# PICRUSt2 itself kept (rows of seqtab_norm = NSTI-filtered)
norm_otus <- rownames(read.delim(gzfile(file.path(pic, "KO_metagenome_out", "seqtab_norm.tsv.gz")),
                                 row.names = 1, check.names = FALSE))
marker <- read.delim(gzfile(file.path(pic, "combined_marker_predicted_and_nsti.tsv.gz")),
                     row.names = 1, check.names = FALSE)
copies <- setNames(marker[["16S_rRNA_Count"]], rownames(marker))
cnt <- t(comm_matrix(ps_p))                                   # taxa x samples, rarefied
otus <- Reduce(intersect, list(norm_otus, rownames(cnt), rownames(of_k)))
sn <- cnt[otus, , drop = FALSE] / copies[otus]
fm_k <- t(sn) %*% of_k[otus, , drop = FALSE] / colSums(sn)
REQ_K <- names(MARKERS)[grepl("^(nifH|amoA|nirK|nirS|nosZ|ureC|phoD|gcd|pqqC)", names(MARKERS))]
sel_k <- summarise_tool(fm_k, geese_of(ps_p), of_k, maaslin_sig("prokaryote"), "PICRUSt2",
                        requested = REQ_K, use_M = FALSE)

# -------------------------------------------- original vs rarefied comparison --
cmp <- lapply(c("fungaltraits", "faprotax", "picrust2"), function(tool) {
  orig <- read.csv(file.path(TAB_DIR, sprintf("func_selected_%s.csv", tool)), check.names = FALSE)
  rar  <- read.csv(file.path(TAB_DIR, sprintf("func_selected_%s_rarefied.csv", tool)), check.names = FALSE)
  full_join(
    orig %>% select(Tool, Function, mean_all, none, low, high, q, letters, tags) %>%
      rename_with(~ paste0(.x, "_orig"), -c(Tool, Function)),
    rar %>% select(Tool, Function, mean_all, none, low, high, q, letters, tags) %>%
      rename_with(~ paste0(.x, "_rar"), -c(Tool, Function)),
    by = c("Tool", "Function"))
}) %>% bind_rows() %>%
  mutate(selected_orig = !is.na(tags_orig) & tags_orig != "",
         selected_rar  = !is.na(tags_rar)  & tags_rar  != "",
         sig05_orig = !is.na(q_orig) & q_orig <= 0.05,
         sig05_rar  = !is.na(q_rar)  & q_rar  <= 0.05)
write.csv(cmp, file.path(TAB_DIR, "func_selected_comparison_rarefied.csv"), row.names = FALSE)

message(sprintf("[rows selected] FungalTraits %d | FAPROTAX %d | PICRUSt2 %d",
                nrow(sel_f), nrow(sel_p), nrow(sel_k)))
chg <- cmp %>% filter(selected_orig != selected_rar | sig05_orig != sig05_rar |
                        replace_na(letters_orig != letters_rar, FALSE))
message("functions whose selection, KW significance or letters changed:")
print(chg %>% select(Tool, Function, q_orig, q_rar, letters_orig, letters_rar,
                     tags_orig, tags_rar) %>% as.data.frame())
