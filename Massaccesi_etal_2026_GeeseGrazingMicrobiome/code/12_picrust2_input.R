# ==============================================================================
# 12_picrust2_input.R -- export the decontaminated prokaryote OTUs for PICRUSt2.
# Inputs : datasets/phyloseq/physeq_prokaryote_clean.rds
# Outputs: output/picrust2/input/{otus.fna, otu_table.tsv}
# Then run (separate conda env):  bash misc/run_picrust2.sh
# ==============================================================================
# Locate the paper directory: this file is <ROOT>/code/<script>.R
ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
source(file.path(ROOT, "functions", "00_setup.R"))
ps  <- readRDS(file.path(PROC_DIR, "physeq_prokaryote_clean.rds"))
dir <- file.path(OUT_DIR, "picrust2", "input"); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
Biostrings::writeXStringSet(refseq(ps), file.path(dir, "otus.fna"))
otu <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) otu <- t(otu)
write.table(data.frame(`#OTU ID` = rownames(otu), otu, check.names = FALSE),
            file.path(dir, "otu_table.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("[ok] %d OTUs x %d samples -> %s", nrow(otu), ncol(otu), dir))
