# ==============================================================================
# 13_fig_functions_selected.R -- predicted-function figure, ONE PANEL PER TOOL
#   A FungalTraits (fungi)   B FAPROTAX (prokaryotes)   C PICRUSt2 (prokaryotes)
#
#   Each panel is a dumbbell plot: one row per function, mean abundance in
#   none / low / high grazing on a log axis. Rows are SELECTED, not exhaustive;
#   a function is shown if it meets any of (tag in the right-hand column):
#     A  among the TOP_N most abundant functions of that tool
#     D  differentially abundant across grazing (Kruskal-Wallis, BH q <= Q_SHOW)
#     M  among the TOP_M functions carried by the most MaAsLin3-significant OTUs
#        (joint q <= 0.1, the Fig 4 threshold), i.e. important in that analysis
#     R  explicitly requested by Reviewer 1 (grapevine-relevant / N and P cycling)
#   Right-hand columns: KW q (BH within tool) and the number of MaAsLin3-significant
#   OTUs carrying the function that are enriched (up) / depleted (down) by grazing.
#
#   Units: FungalTraits, FAPROTAX = % of reads (decontaminated counts, TSS);
#          PICRUSt2 = predicted gene copies per genome (KO abundance / 16S-copy-
#          normalised OTU abundance).
#
# Inputs : datasets/phyloseq/physeq_*_clean.rds, results/func_otu_annotation_*.csv
#          (11_functional_traits.R), datasets/picrust2/ (or a fresh results/picrust2/out/) (misc/run_picrust2.sh),
#          datasets/maaslin3_*/significant_results.tsv (07_maaslin3.R)
# Outputs: results/func_selected_{fungaltraits,faprotax,picrust2}.csv
#          figures/Fig_5_functions_selected.pdf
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

# samples x functions matrix from an OTU x function 0/1 (or copy-number) matrix
func_matrix <- function(ra, otu_func) {
  otu_func <- otu_func[match(colnames(ra), rownames(otu_func)), , drop = FALSE]
  otu_func[is.na(otu_func)] <- 0
  ra %*% as.matrix(otu_func)
}

# MaAsLin3-significant OTUs (joint q <= 0.1) and their direction (sign of the
# strongest association across levels/models)
maaslin_sig <- function(marker) {
  f <- file.path(maaslin_dir(marker), "significant_results.tsv")
  read.delim(f) %>% filter(metadata == "Geese", qval_joint <= 0.1) %>%
    group_by(feature) %>% slice_min(qval_joint, n = 1, with_ties = FALSE) %>% ungroup() %>%
    transmute(OTU_ID = feature, dir = ifelse(coef > 0, "up", "down"))
}

# use_M = FALSE for PICRUSt2: marker genes are predicted in hundreds of OTUs, so
# "carried by many MaAsLin3 OTUs" only means "widespread"; the counts are still shown.
summarise_tool <- function(fm, geese, otu_func, sig, tool, requested = character(),
                           use_M = TRUE) {
  fm <- fm[, colSums(fm) > 0, drop = FALSE]
  fm <- fm[, order(!colnames(fm) %in% requested), drop = FALSE]   # requested names win a merge
  # merge functions carried by exactly the same OTUs (FAPROTAX nests groups, e.g.
  # denitrification / nitrate denitrification / nitrite respiration can all be one
  # OTU); keep the first name, note how many identical groups were folded into it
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
  # post-hoc: which grazing levels differ? Pairwise Wilcoxon (BH) compact letters,
  # same as Figs 1/3, computed only where the KW test is significant (q <= 0.05)
  sig_fun <- stats$Function[!is.na(stats$q) & stats$q <= 0.05]
  lett <- vapply(stats$Function, function(f) {
    if (!f %in% sig_fun) return("")
    lt <- CompSampl(as.data.frame(long[long$Function == f, ]), formula(value ~ Geese))
    paste(lt[GEESE_LEVELS, "Letters"], collapse = " ")
  }, character(1))
  stats$letters <- lett[stats$Function]
  # MaAsLin3 link: how many significant OTUs carry each function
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
  write.csv(stats, file.path(TAB_DIR, sprintf("func_selected_%s.csv", tolower(tool))), row.names = FALSE)
  stats %>% filter(tags != "")
}

# ------------------------------------------------------------ A FungalTraits --
ps_f  <- readRDS(file.path(PROC_DIR, "physeq_fungi_clean.rds"))
ann_f <- read.csv(func_annotation_file("fungi"), check.names = FALSE)
life  <- ifelse(is.na(ann_f$primary_lifestyle), NA, gsub("_", " ", ann_f$primary_lifestyle))
lv    <- sort(unique(na.omit(life)))
of_f  <- sapply(lv, function(l) as.integer(life %in% l))
CURATED_F <- c("Arbuscular mycorrhizal", "Trunk-disease genera", "Black-foot genera")
of_f  <- cbind(of_f, sapply(CURATED_F, function(g) as.integer(ann_f[[g]] %in% c(TRUE, "TRUE"))))
colnames(of_f) <- paste0(toupper(substr(colnames(of_f), 1, 1)), substring(colnames(of_f), 2))
# AM status from phylum supersedes the genus-level FungalTraits label
of_f  <- of_f[, !duplicated(colnames(of_f), fromLast = TRUE), drop = FALSE]   # keep the curated (last) AM column
rownames(of_f) <- ann_f$OTU_ID
sel_f <- summarise_tool(func_matrix(rel_abund(ps_f), of_f), geese_of(ps_f), of_f,
                        maaslin_sig("fungi"), "FungalTraits", requested = CURATED_F)

# -------------------------------------------------------------- B FAPROTAX ---
ps_p  <- readRDS(file.path(PROC_DIR, "physeq_prokaryote_clean.rds"))
ann_p <- read.csv(func_annotation_file("prokaryote"), check.names = FALSE)
tax_cols <- c("OTU_ID", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "FAPROTAX_any")
of_p  <- as.matrix(ann_p[, setdiff(names(ann_p), tax_cols)]); rownames(of_p) <- ann_p$OTU_ID
of_p  <- (of_p > 0) * 1L
# FAPROTAX nests groups (e.g. aerobic_ammonia_oxidation within nitrification);
# drop the most generic umbrella groups that would otherwise dominate "A"
of_p  <- of_p[, !colnames(of_p) %in% c("chemoheterotrophy", "aerobic_chemoheterotrophy"), drop = FALSE]
colnames(of_p) <- gsub("_", " ", colnames(of_p))
colnames(of_p) <- paste0(toupper(substr(colnames(of_p), 1, 1)), substring(colnames(of_p), 2))
REQ_P <- c("Nitrogen fixation", "Nitrification", "Ureolysis", "Denitrification")
sel_p <- summarise_tool(func_matrix(rel_abund(ps_p), of_p), geese_of(ps_p), of_p,
                        maaslin_sig("prokaryote"), "FAPROTAX", requested = REQ_P)

# -------------------------------------------------------------- C PICRUSt2 ---
pic <- picrust_dir()
read_ko <- function(f) {                        # PICRUSt2 2.6 names columns "ko:Kxxxxx"
  m <- read.delim(gzfile(f), row.names = 1, check.names = FALSE)
  colnames(m) <- sub("^ko:", "", colnames(m)); m
}
# PICRUSt2 places every OTU in BOTH the bacterial and archaeal trees and writes the
# per-OTU best domain to combined_KO_predicted; reading bac_KO_predicted alone would
# give archaeal ammonia oxidisers (Nitrososphaera) bacterial gene predictions.
ko_otu <- read_ko(file.path(pic, "combined_KO_predicted.tsv.gz"))
marker_16s <- read.delim(gzfile(file.path(pic, "KO_metagenome_out", "seqtab_norm.tsv.gz")),
                         row.names = 1, check.names = FALSE)
MARKERS <- c(
  # nitrogen
  "nifH (N fixation)" = "K02588", "amoA (NH3 oxidation)" = "K10944", "hao (NH2OH oxidation)" = "K10535",
  "narG (NO3- reduction)" = "K00370", "napA (NO3- reduction)" = "K02567",
  "nirK (NO2- -> NO)" = "K00368", "nirS (NO2- -> NO)" = "K15864", "norB (NO -> N2O)" = "K04561",
  "nosZ (N2O -> N2)" = "K00376", "nrfA (DNRA)" = "K03385", "ureC (urea hydrolysis)" = "K01428",
  # phosphorus
  "phoD (org. P mineral.)" = "K01113", "phoA (org. P mineral.)" = "K01077",
  "appA (phytase)" = "K01093", "phnX (phosphonate)" = "K05306",
  "gcd (P solubilisation)" = "K00117", "pqqC (P solubilisation)" = "K06137",
  "ppk (polyP synthesis)" = "K00937", "pstS (Pi uptake)" = "K02040",
  # carbon decomposition
  "chiA (chitinase)" = "K01183", "bglX (beta-glucosidase)" = "K05349",
  "endoglucanase" = "K01179")
MARKERS <- MARKERS[MARKERS %in% colnames(ko_otu)]
of_k <- as.matrix(ko_otu[, MARKERS]); colnames(of_k) <- names(MARKERS)
# per-sample copies per genome = sum_OTU(norm. abundance x copies) / sum_OTU(norm. abundance)
sn <- as.matrix(marker_16s); sn <- sn[rownames(sn) %in% rownames(of_k), , drop = FALSE]
fm_k <- t(sn) %*% of_k[rownames(sn), , drop = FALSE] / colSums(sn)
REQ_K <- names(MARKERS)[grepl("^(nifH|amoA|nirK|nirS|nosZ|ureC|phoD|gcd|pqqC)", names(MARKERS))]
sel_k <- summarise_tool(fm_k, geese_of(ps_p), of_k, maaslin_sig("prokaryote"), "PICRUSt2",
                        requested = REQ_K, use_M = FALSE)

# --------------------------------------------------------------- plotting ----
TXT <- 8.5
q_txt <- function(q) ifelse(is.na(q), "", ifelse(q < 0.001, "<0.001", sprintf("%.3f", q)))
q_star <- function(q) ifelse(is.na(q), "", ifelse(q <= 0.001, "***", ifelse(q <= 0.01, "**",
                      ifelse(q <= 0.05, "*", ""))))

dumbbell <- function(sel, title, xlab) {
  sel <- sel %>% arrange(mean_all) %>%
    mutate(Function = factor(Function, levels = Function))
  ylabs <- setNames(sel$Label, sel$Function)
  pts <- sel %>% select(Function, none, low, high) %>%
    pivot_longer(-Function, names_to = "Geese", values_to = "value") %>%
    mutate(Geese = factor(Geese, levels = GEESE_LEVELS),
           value = pmax(value, 1e-4))            # zeros onto the log axis floor
  rng <- pts %>% group_by(Function) %>% summarise(lo = min(value), hi = max(value))
  xr  <- range(pts$value); xmax <- xr[2] * 4
  # text columns sit to the right of the data, spaced as a fixed FRACTION of the
  # panel's log range so they never crowd however many decades the data span
  lo <- log10(xr[1] / 1.5); hi <- log10(xmax); st <- (hi - lo) * 0.17
  xo <- 10^(hi + 0.65 * st); xq <- 10^(hi + 1.6 * st); xl <- 10^(hi + 2.75 * st)
  xm <- 10^(hi + 3.95 * st); xt <- 10^(hi + 4.95 * st)
  hdr <- tibble(x = c(xo, xq, xl, xm, xt),
                lab = c("OTUs", "KW q", "Wilcoxon\nN  L  H", "MaAsLin3\nOTUs ↑/↓", "sel."))
  brk <- 10^(-4:2); brk <- brk[brk >= xr[1] / 1.5 & brk <= xmax]
  ggplot(pts, aes(value, Function)) +
    geom_segment(data = rng, aes(x = lo, xend = hi, y = Function, yend = Function),
                 colour = "grey60", linewidth = 0.8, inherit.aes = FALSE) +
    geom_point(aes(colour = Geese, shape = Geese), size = 2.3) +
    geom_text(data = sel, aes(x = xo, y = Function, label = n_otus),
              size = TXT / 3.2, hjust = 0.5, inherit.aes = FALSE) +
    geom_text(data = sel, aes(x = xq, y = Function, label = paste0(q_txt(q), q_star(q)),
                              fontface = ifelse(!is.na(q) & q <= 0.05, "bold", "plain")),
              size = TXT / 3.2, hjust = 0.5, inherit.aes = FALSE) +
    geom_text(data = sel, aes(x = xl, y = Function, label = letters),
              size = TXT / 3.2, hjust = 0.5, inherit.aes = FALSE) +
    geom_text(data = sel, aes(x = xm, y = Function,
                              label = ifelse(n_sig > 0, sprintf("%d / %d", n_up, n_down), "–")),
              size = TXT / 3.2, hjust = 0.5, inherit.aes = FALSE) +
    geom_text(data = sel, aes(x = xt, y = Function, label = tags),
              size = TXT / 3.2, hjust = 0.5, colour = "grey30", inherit.aes = FALSE) +
    geom_text(data = hdr, aes(x = x, y = nrow(sel) + 0.9, label = lab), size = TXT / 3.4,
              fontface = "bold", lineheight = 0.85, vjust = 0, inherit.aes = FALSE) +
    geom_vline(xintercept = 10^(hi + 0.15 * st), colour = "grey85") +
    scale_x_log10(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE),
                  breaks = brk) +
    scale_y_discrete(labels = ylabs) +
    coord_cartesian(xlim = c(xr[1] / 1.5, 10^(hi + 5.45 * st)), ylim = c(0.6, nrow(sel) + 1.6),
                    clip = "off") +
    scale_geese_col() + scale_geese_shape() +
    labs(title = title, x = xlab, y = NULL) +
    theme_bw() +
    theme(plot.title = element_text(size = TXT + 1.5, face = "bold"),
          axis.text.y = element_text(size = TXT), axis.text.x = element_text(size = TXT - 1),
          axis.title.x = element_text(size = TXT, hjust = 0.25),
          panel.grid.minor = element_blank(), panel.grid.major.y = element_line(colour = "grey93"),
          legend.position = "none", plot.margin = margin(4, 8, 2, 4))
}

pA <- dumbbell(sel_f, "Fungi — FungalTraits lifestyles", "% of fungal reads (log scale)")
pB <- dumbbell(sel_p, "Prokaryotes — FAPROTAX functions", "% of prokaryotic reads (log scale)")
pC <- dumbbell(sel_k, "Prokaryotes — PICRUSt2 marker genes", "Predicted copies per genome (log scale)")

legend <- get_legend(pA + theme(legend.position = "bottom", legend.title = element_blank(),
                                legend.text = element_text(size = TXT + 1)))
n_rows <- c(nrow(sel_f), nrow(sel_p), nrow(sel_k)) + 3
Fig <- ggarrange(pA, pB, pC, ncol = 1, heights = n_rows, labels = c("A", "B", "C"),
                 font.label = list(size = 13, face = "bold"),
                 legend.grob = legend, legend = "bottom")
out <- file.path(FIG_DIR, "Fig_5_functions_selected.pdf")
ggsave(out, Fig, width = 8.5, height = 0.22 * sum(n_rows) + 1.2, device = cairo_pdf)
message("[fig] ", out, sprintf("  (rows: %d / %d / %d)", nrow(sel_f), nrow(sel_p), nrow(sel_k)))

# console summary of the post-hoc letters for the significant rows
print(bind_rows(sel_f, sel_p, sel_k) %>% filter(letters != "") %>%
        transmute(Tool, Function, none = signif(none, 3), low = signif(low, 3),
                  high = signif(high, 3), q = signif(q, 2), letters) %>% as.data.frame())
