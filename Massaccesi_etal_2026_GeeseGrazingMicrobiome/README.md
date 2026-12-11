# 📘 Code for Massaccesi et al.

## **Title:** "Soil microbial microbiome in a vineyard grazed with geese"

## 📖 Citation (unpublished)

**Authors:** Massaccesi, Benucci, Massacci
<!-- TODO before publishing: complete author list with affiliations, and the corresponding author -->

Corresponding author: benucci@msu.edu

## **Journal:** _TODO — journal, status and DOI once submitted/accepted._

**Status:** Unpublished. To use this code, please contact the corresponding author.

---

## 🔬 What this is

Soil fungal (ITS) and prokaryotic (16S rRNA) amplicon analysis of an organic vineyard grazed by
geese at three intensities (none / low / high; 6 replicates each, plus extraction and mock
controls). The scripts here are the ones behind the five manuscript figures: they go from the
UPARSE OTU tables to the finished PDFs via decontamination, rarefaction, Hill-number alpha
diversity, PCoA / dispersion / PERMANOVA, per-phylum OTU richness, MaAsLin3 differential
abundance and prevalence modelling, and predicted functions (FungalTraits, FAPROTAX and
PICRUSt2; added in revision as Figure 5, together with a rarefaction sensitivity check).

> **Study design caveat:** each grazing level corresponds to a *single* vineyard area, with the six
> replicates being subsamples within that area. Grazing is therefore confounded with area, and all
> results are reported as associations, not causal effects of grazing.

---

## 📂 Repository Structure

```
├── code
│   ├── 01_import.R                  raw OTU tables + taxonomy + fasta -> phyloseq objects
│   ├── 02_decontam.R                decontam (prevalence) + drop controls        -> *_clean
│   ├── 03_rarefy.R                  rarefaction curves + even-depth rarefaction  -> *_rar
│   ├── 04_alpha.R                   Hill-number alpha diversity (q = 0, 1, 2)
│   ├── 05_beta.R                    PCoA / CAP, betadisper, PERMANOVA
│   ├── 06_unique_otus.R             per-phylum OTU richness (Kruskal-Wallis + Wilcoxon)
│   ├── 07_maaslin3.R                MaAsLin3 abundance + prevalence models
│   ├── 08_fig_alpha_beta.R          beta panels + PERMANOVA effect sizes -> final Fig 2
│   ├── 09_fig_maaslin3_combined.R   MaAsLin3 as one two-panel figure     -> final Fig 4
│   ├── 10_fig3_single_row.R         per-phylum richness re-laid out in one row
│   ├── 11_functional_traits.R       (optional) OTU -> function annotations: FungalTraits +
│   │                                curated grapevine groups, FAPROTAX via microeco
│   ├── 12_picrust2_input.R          (optional) export OTU fasta + counts for PICRUSt2
│   ├── 13_fig_functions_selected.R  function selection (A/D/M/R) + stats (TSS, unrarefied)
│   ├── 14_fig_functions_heatmap.R   final Fig 5: grouped heatmap + dot panel (3 variants)
│   ├── 15_functions_selected_rarefied.R    same stats on the even-depth rarefaction
│   ├── 16_fig_functions_heatmap_rarefied.R Fig 5, rarefied replicate (sensitivity check)
│   ├── install_packages.R           CRAN + Bioconductor installs
│   └── run_all.R                    runs every step above, in order
├── datasets
│   ├── 16S
│   │   ├── otu_table_16s_UPARSE.txt     OTU table (UPARSE)
│   │   ├── taxonomy_16s_RDP.txt         RDP classifier assignments + per-rank confidence
│   │   └── otus.fasta                   OTU representative sequences
│   ├── ITS
│   │   ├── otu_table_ITS_UPARSE_R1.txt  OTU table (UPARSE, forward read)
│   │   ├── otus_R1.fasta                OTU representative sequences
│   │   ├── constax_taxonomy.txt         CONSTAX2 consensus ranks (Kingdom..Species)
│   │   └── rdp_taxonomy.txt             RDP classifier kingdom call (Fungi / mock flag)
│   ├── mapping_16s.txt                  sample metadata, prokaryotes
│   ├── mapping_ITS.txt                  sample metadata, fungi
│   ├── phyloseq
│   │   ├── physeq_{fungi,prokaryote}_filt.rds    imported + prefiltered (01)
│   │   ├── physeq_{fungi,prokaryote}_clean.rds   decontaminated (02)
│   │   ├── physeq_{fungi,prokaryote}_rar.rds     rarefied (03)
│   │   └── panels_{alpha,beta}.rds              saved ggplot panels (04, 05)
│   ├── maaslin3_{fungi,prokaryote}
│   │   ├── all_results.tsv              every MaAsLin3 abundance/prevalence row
│   │   └── significant_results.tsv      jointly significant features
│   ├── func_annotations                 OTU -> function tables written by 11 (shipped so
│   │                                    13/15 run without microeco)
│   └── picrust2                         the three PICRUSt2 2.6.2 outputs used by 13/15:
│                                        per-OTU KO copy numbers, per-OTU 16S copies +
│                                        NSTI, and the 16S-normalised count table
├── functions
│   └── 00_setup.R                   paths, palettes, plotting theme, shared helpers
├── misc
│   └── run_picrust2.sh              how PICRUSt2 2.6.2 was run (conda env, full pipeline)
├── LICENSE
└── README.md
```

Only the files the pipeline actually reads are included — the sequencing outputs also hold UNOISE
and reverse-read (R2) variants, which this analysis does not use. `results/` and `figures/` are
created on the fly and are not tracked.

---

## 🚀 Clone and Use

```bash
# clone the main repo
git clone https://github.com/Gian77/Published-R-Code.git

cd Published-R-Code/Massaccesi_etal_2026_GeeseGrazingMicrobiome

Rscript code/install_packages.R    # first time only
Rscript code/run_all.R             # the whole pipeline
Rscript code/04_alpha.R            # or any single step
```

Paths are resolved from the location of the script, so there is nothing to edit and no working
directory to set — `Rscript code/05_beta.R` works from anywhere. Running a chunk at a time inside
an IDE works too, as long as this folder is the working directory (or `GEESE_PROJ_DIR` points at
it). Results are written to `results/` (CSV, MaAsLin3 output) and `figures/` (PDF).

**Run order.** Scripts `01 → 02 → 03` build the phyloseq objects; `04`, `05`, `06` and `07` are
independent of each other and can be run in any order afterwards; `08`, `09` and `10` only
re-assemble figures. The Figure 5 chain is `13 → 14` (and `15 → 16` for the rarefied
sensitivity check). The phyloseq objects, the MaAsLin3 results, the function annotations and
the PICRUSt2 outputs are shipped in `datasets/`, so `04`, `05`, `06`, `09`, `10`, `13`–`16`
run straight from a fresh clone. Exceptions and options:

- `08_fig_alpha_beta.R` reads `results/adonis_results.csv` and `results/pairwise_adonis.csv`, so
  **`05_beta.R` has to be run first**.
- `07_maaslin3.R` rewrites the MaAsLin3 output under `results/`; `09` and `13` use it when
  present and fall back on the copies in `datasets/` otherwise.
- `11_functional_traits.R` (needs microeco) and `12_picrust2_input.R` are optional recomputes of
  the shipped annotations; fresh copies written to `results/` automatically take precedence.
  PICRUSt2 itself runs outside R (`misc/run_picrust2.sh`, its own conda environment); only its
  three output files in `datasets/picrust2/` are needed by the R scripts.

`05_beta.R` (permutation tests over 100 rarefactions) and `07_maaslin3.R` (model fitting, 4 cores)
are the slow steps — minutes, not seconds. Everything else is fast. Note that `Rscript` leaves a
stray `Rplots.pdf` in whatever directory it is launched from.

---

## 🖼️ Figures

| Manuscript figure | Built by | File in `figures/` |
|---|---|---|
| Fig 1 — Hill-number alpha diversity (q = 0, 1, 2), fungi and prokaryotes | `04_alpha.R` | `Fig_1_alpha.pdf` |
| Fig 2 — PCoA + dispersion per marker, with PERMANOVA effect sizes (R² at one decimal, legend inside panel d, as submitted) | `05_beta.R` → `08_fig_alpha_beta.R` | `Fig_2_beta_permanova.pdf` |
| Fig 3 — per-phylum OTU richness across grazing levels | `06_unique_otus.R` | `Fig_3_phylum_richness.pdf` |
| Fig 4 — MaAsLin3: coefficient summary (A) and enriched/depleted association counts (B), panel B on panel A's P_FDR palette (v2, as submitted) | `07_maaslin3.R` → `09_fig_maaslin3_combined.R` | `Fig_4_5_maaslin3_combined_v2.pdf` |
| Fig 5 — predicted functions (FungalTraits / FAPROTAX / PICRUSt2): grouped z-score heatmap + group-mean dots (revision) | `13_fig_functions_selected.R` → `14_fig_functions_heatmap.R` | `Fig_5_functions_heatmap_dots_plain.pdf` |
| Figs S1–S2 — rarefaction curves | `03_rarefy.R` | `FigS1_rarecurve_fungi.pdf`, `FigS2_rarecurve_prokaryotes.pdf` |

Alternative layouts of the same results, produced alongside the originals:

- `Fig_4_5_maaslin3_combined.pdf` — Figure 4 with panel B in its own colours
  (`09_fig_maaslin3_combined.R`).
- `Fig_9_maaslin3.pdf` and `Fig_10_maaslin3_summary.pdf` — the two halves of Figure 4 as
  standalone plots (`07_maaslin3.R`).
- `Fig_3_phylum_richness_singlerow.pdf` — Figure 3 with all phyla in a single row
  (`10_fig3_single_row.R`).
- `Fig_1_alpha_beta.pdf`, `Fig_2_permanova.pdf`, `Fig_1_alpha_beta_permanova.pdf` —
  alpha+beta merges and the standalone R² barplot (`08_fig_alpha_beta.R`).
- `Fig_5_functions_heatmap.pdf` (dots in the grazing colours) and
  `Fig_5_functions_heatmap_dots_gradient.pdf` (dots filled with the heatmap gradient) —
  style variants of Figure 5 (`14_fig_functions_heatmap.R`); `Fig_5_functions_selected.pdf`
  is the dumbbell draft from `13_fig_functions_selected.R`.
- `Fig_5_functions_heatmap_dots_plain_rarefied.pdf` — Figure 5 rebuilt on the even-depth
  rarefaction (`15`–`16`); `results/func_selected_comparison_rarefied.csv` compares the two
  analyses function by function.

---

## 📊 Statistics behind each figure

- **Alpha diversity:** Hill numbers via `vegan::renyi(hill = TRUE)`, averaged over 100 rarefactions
  to the minimum library size — the *metric* is averaged, not the counts. Points are per-sample, the
  open diamond is the median, whiskers are the 25th–75th percentiles, letters are pairwise Wilcoxon
  (BH-adjusted).
- **Beta diversity:** Bray–Curtis averaged over 100 rarefactions (`vegan::avgdist`), PCoA by
  `cmdscale`, dispersion by `betadisper` + `permutest`, PERMANOVA by `adonis2` with 999
  permutations. Omnibus p-values are uncorrected; pairwise contrasts are BH-adjusted.
- **Per-phylum richness:** per-sample OTU counts within each phylum, Kruskal–Wallis per phylum with
  BH across phyla (only p ≤ 0.05 phyla are plotted), then pairwise Wilcoxon (BH) compact letters.
  "Unclassified" is excluded as a database gap.
- **MaAsLin3:** `~ Geese` with TSS normalization, LOG transform, augmentation and standardization,
  `max_significance = 0.1`. A feature is significant on its joint (Fisher-combined abundance +
  prevalence) FDR, and both of its rows are counted in the association-count panel.
- **Predicted functions (Fig 5):** FungalTraits genus-level lifestyles plus curated
  grapevine-relevant groups (AMF = all Glomeromycota; trunk-disease and black-foot genera),
  FAPROTAX 1.2.12 via microeco, and PICRUSt2 2.6.2 marker genes (copies per genome =
  KO abundance / 16S-copy-normalised OTU abundance). Values are % of reads (TSS of the
  decontaminated counts — the same input MaAsLin3 uses) or copies per genome. Per function:
  Kruskal–Wallis across grazing levels with BH within tool, pairwise Wilcoxon (BH) compact
  letters where *q* ≤ 0.05. Displayed rows are selected as most **A**bundant, **D**ifferential
  (*q* ≤ 0.10), carried by the most **M**aAsLin3-significant OTUs, or **R**equested for
  agronomic relevance.
- **Rarefaction sensitivity (scripts 15–16):** the entire Figure 5 selection + testing pipeline
  repeated on the single even-depth rarefaction reproduces all significant results with the
  same directions (BH-adjusted *q*-values of the two analyses correlate at *r* = 0.99 on the
  log scale across all 76 functions tested).

---

## 💻 Environment

Reproduced on the MSU ICER HPCC under a conda environment with R 4.5.2:

| package | version |
|---|---|
| R | 4.5.2 |
| phyloseq | 1.54.2 |
| vegan | 2.7.5 |
| ggplot2 | 4.0.3 |
| ggpubr | 0.6.3 |
| ggtext | 0.1.2 |
| maaslin3 | 1.2.0 |
| decontam | 1.30.0 |
| multcompView | 0.1.11 |
| gridExtra | 2.3 |
| Biostrings | 2.78.0 |
| tidyverse | 2.0.0 |
| patchwork | 1.3.2 |
| microeco | 2.4.1 |
| PICRUSt2 | 2.6.2 (own conda env, outside R) |

All randomness is seeded (`set.seed(2024)` in `functions/00_setup.R`, plus explicit seeds inside the
rarefaction helpers), so reruns reproduce the shipped results exactly.
