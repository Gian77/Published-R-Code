# ==============================================================================
# 11_functional_traits.R -- taxonomy-based functional inference (Reviewer 1).
#   Fungi       : FungalTraits (Polme et al. 2020; genus-level primary lifestyle),
#                 plus curated grapevine-relevant groups:
#                   - arbuscular mycorrhizal fungi = all Glomeromycota OTUs
#                   - grapevine trunk-disease genera (Petri/esca, Botryosphaeria
#                     dieback, Eutypa/Phomopsis dieback)
#                   - black-foot disease genera
#   Prokaryotes : FAPROTAX 1.2.12 (Louca et al. 2016) via microeco::trans_func.
#   Databases are the copies shipped with microeco (2.4.1).
#
#   Per sample, each group's value is the summed relative abundance (% of reads)
#   of the OTUs assigned to it, from the decontaminated, non-rarefied counts
#   (*_clean, TSS) -- the same input MaAsLin3 uses. Kruskal-Wallis across grazing
#   levels, BH-adjusted across the groups tested within each tool; pairwise
#   Wilcoxon compact letters (CompSampl) as in Figs 1 and 3.
#
# Inputs : datasets/phyloseq/physeq_{fungi,prokaryote}_clean.rds
# Outputs: results/func_otu_annotation_{fungi,prokaryote}.csv  (OTU -> groups)
#          results/func_group_abundance.csv   (long: tool, group, sample, Geese, value)
#          results/func_group_tests.csv       (KW p, BH padj, coverage)
#          results/func_traits.rds
# ==============================================================================

# Locate the paper directory: this file is <ROOT>/code/<script>.R
ROOT <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(dirname(normalizePath(f[1]))) else getwd()
})
source(file.path(ROOT, "functions", "00_setup.R"))
suppressPackageStartupMessages(library(microeco))

rel_abund <- function(ps) {                     # samples x OTUs, % of reads
  m <- comm_matrix(ps)
  100 * m / rowSums(m)
}
geese_of <- function(ps) {
  meta <- as(sample_data(ps), "data.frame")
  factor(meta[["Geese"]], levels = GEESE_LEVELS)
}

# ------------------------------------------------------------------ FUNGI -----
ps_f  <- readRDS(file.path(PROC_DIR, "physeq_fungi_clean.rds"))
tax_f <- as.data.frame(as.matrix(tax_table(ps_f)))
tax_f$OTU_ID <- rownames(tax_f)

data(fungi_func_FungalTraits, package = "microeco")
ft <- fungi_func_FungalTraits %>%
  transmute(Genus = GENUS, primary_lifestyle, Secondary_lifestyle,
            Plant_pathogenic_capacity_template, Animal_biotrophic_capacity_template) %>%
  distinct(Genus, .keep_all = TRUE)

# Grapevine pathogens (genus level). Trunk diseases: Petri disease/esca
# (Phaeomoniella, Phaeoacremonium, Cadophora, Fomitiporia), Botryosphaeria dieback
# (Botryosphaeria, Diplodia, Dothiorella, Lasiodiplodia, Neofusicoccum, Spencermartinsia),
# Eutypa dieback (Eutypa, Eutypella, Cryptovalsa, Diatrype), Phomopsis dieback
# (Diaporthe). Black foot: Campylocarpon, Cylindrocarpon, Dactylonectria,
# Ilyonectria, Neonectria, Thelonectria, Cylindrocladiella.
# Refs: Gramaje et al. 2018 Plant Dis 102:12; Agusti-Brisach & Armengol 2013
# Phytopathol Mediterr 52:245.
GTD_GENERA <- c("Phaeomoniella", "Phaeoacremonium", "Cadophora", "Fomitiporia",
                "Botryosphaeria", "Diplodia", "Dothiorella", "Lasiodiplodia",
                "Neofusicoccum", "Spencermartinsia", "Eutypa", "Eutypella",
                "Cryptovalsa", "Diatrype", "Diaporthe")
BLACKFOOT_GENERA <- c("Campylocarpon", "Cylindrocarpon", "Dactylonectria", "Ilyonectria",
                      "Neonectria", "Thelonectria", "Cylindrocladiella")

ann_f <- tax_f %>%
  left_join(ft, by = "Genus") %>%
  mutate(
    FT_matched            = !is.na(primary_lifestyle),
    `Arbuscular mycorrhizal` = Phylum == "Glomeromycota",
    `Plant pathogens`     = primary_lifestyle %in% "plant_pathogen",
    `Trunk-disease genera` = Genus %in% GTD_GENERA,
    `Black-foot genera`   = Genus %in% BLACKFOOT_GENERA,
    `Soil saprotrophs`    = primary_lifestyle %in% "soil_saprotroph",
    `Litter saprotrophs`  = primary_lifestyle %in% "litter_saprotroph",
    `Wood saprotrophs`    = primary_lifestyle %in% "wood_saprotroph",
    `Dung saprotrophs`    = primary_lifestyle %in% "dung_saprotroph",
    `Mycoparasites`       = primary_lifestyle %in% "mycoparasite",
    `Animal parasites`    = primary_lifestyle %in% c("animal_parasite", "animal-associated",
                                                     "animal_endosymbiont"))
FUNGAL_GROUPS <- c("Arbuscular mycorrhizal", "Plant pathogens", "Trunk-disease genera",
                   "Black-foot genera", "Soil saprotrophs", "Litter saprotrophs",
                   "Wood saprotrophs", "Dung saprotrophs", "Mycoparasites", "Animal parasites")
write.csv(ann_f, file.path(TAB_DIR, "func_otu_annotation_fungi.csv"), row.names = FALSE)

ra_f <- rel_abund(ps_f)
group_sums <- function(ra, ann, groups, id = "OTU_ID") {
  ann <- ann[match(colnames(ra), ann[[id]]), ]
  sapply(groups, function(g) rowSums(ra[, ann[[g]] %in% TRUE, drop = FALSE]))
}
val_f <- group_sums(ra_f, ann_f, FUNGAL_GROUPS)

# primary-lifestyle composition (all lifestyles; for the stacked overview panel)
life_f <- ann_f$primary_lifestyle[match(colnames(ra_f), ann_f$OTU_ID)]
life_f[is.na(life_f)] <- "unassigned"
life_comp <- as.data.frame(t(rowsum(t(ra_f), group = life_f))) %>%
  rownames_to_column("SampleID") %>%
  pivot_longer(-SampleID, names_to = "lifestyle", values_to = "value") %>%
  mutate(Geese = geese_of(ps_f)[match(SampleID, sample_names(ps_f))])

cov_f <- tibble(Tool = "FungalTraits",
                otus_matched = sum(ann_f$FT_matched),
                otus_total = nrow(ann_f),
                reads_matched_pct = mean(rowSums(ra_f[, ann_f$OTU_ID[ann_f$FT_matched], drop = FALSE])))
message(sprintf("FungalTraits: %d/%d OTUs matched at genus (%.1f%% of reads on average)",
                cov_f$otus_matched, cov_f$otus_total, cov_f$reads_matched_pct))

# ------------------------------------------------------------ PROKARYOTES -----
ps_p  <- readRDS(file.path(PROC_DIR, "physeq_prokaryote_clean.rds"))
tax_p <- as.data.frame(as.matrix(tax_table(ps_p)))
prefix <- c(Kingdom = "k__", Phylum = "p__", Class = "c__", Order = "o__",
            Family = "f__", Genus = "g__")
tax_mt <- tax_p[, names(prefix)]
for (r in names(prefix))
  tax_mt[[r]] <- paste0(prefix[[r]], ifelse(tax_mt[[r]] == "Unclassified", "", tax_mt[[r]]))

otu_mt  <- as.data.frame(as(otu_table(ps_p), "matrix"))
if (!taxa_are_rows(ps_p)) otu_mt <- as.data.frame(t(otu_mt))
meta_mt <- as(sample_data(ps_p), "data.frame")
mt <- microtable$new(otu_table = otu_mt, sample_table = meta_mt, tax_table = tax_mt,
                     auto_tidy = TRUE)

tf <- trans_func$new(mt)
tf$cal_spe_func(prok_database = "FAPROTAX")
spe_func <- tf$res_spe_func                     # OTU x function, 0/1
FAPROTAX_GROUPS <- c(
  "Nitrogen fixation"   = "nitrogen_fixation",
  "Nitrification"       = "nitrification",
  "Denitrification"     = "denitrification",
  "Nitrate reduction"   = "nitrate_reduction",
  "Ureolysis"           = "ureolysis",
  "Chitinolysis"        = "chitinolysis",
  "Cellulolysis"        = "cellulolysis",
  "Aromatic compound degradation" = "aromatic_compound_degradation",
  "Animal parasites or symbionts" = "animal_parasites_or_symbionts",
  "Human pathogens"     = "human_pathogens_all",
  "Mammal gut"          = "mammal_gut")
missing <- setdiff(FAPROTAX_GROUPS, colnames(spe_func))
if (length(missing)) message("FAPROTAX groups not in output: ", paste(missing, collapse = ", "))
FAPROTAX_GROUPS <- FAPROTAX_GROUPS[FAPROTAX_GROUPS %in% colnames(spe_func)]

ann_p <- data.frame(OTU_ID = rownames(spe_func), spe_func, check.names = FALSE) %>%
  left_join(tax_p %>% rownames_to_column("OTU_ID"), by = "OTU_ID")
ann_p$FAPROTAX_any <- rowSums(spe_func) > 0
write.csv(ann_p, file.path(TAB_DIR, "func_otu_annotation_prokaryote.csv"), row.names = FALSE)

ra_p <- rel_abund(ps_p)
ann_p_bool <- ann_p
for (g in FAPROTAX_GROUPS) ann_p_bool[[g]] <- ann_p_bool[[g]] > 0
val_p <- group_sums(ra_p, ann_p_bool, unname(FAPROTAX_GROUPS))
colnames(val_p) <- names(FAPROTAX_GROUPS)

cov_p <- tibble(Tool = "FAPROTAX",
                otus_matched = sum(ann_p$FAPROTAX_any),
                otus_total = nrow(ann_p),
                reads_matched_pct = mean(rowSums(ra_p[, ann_p$OTU_ID[ann_p$FAPROTAX_any], drop = FALSE])))
message(sprintf("FAPROTAX: %d/%d OTUs assigned >= 1 function (%.1f%% of reads on average)",
                cov_p$otus_matched, cov_p$otus_total, cov_p$reads_matched_pct))

# ------------------------------------------------------------- statistics -----
to_long <- function(val, ps, tool) {
  as.data.frame(val) %>% rownames_to_column("SampleID") %>%
    pivot_longer(-SampleID, names_to = "Group", values_to = "value") %>%
    mutate(Tool = tool, Geese = geese_of(ps)[match(SampleID, sample_names(ps))])
}
long <- bind_rows(to_long(val_f, ps_f, "FungalTraits"),
                  to_long(val_p, ps_p, "FAPROTAX"))

# OTUs contributing to each group (for the caption / text)
n_otus <- bind_rows(
  tibble(Tool = "FungalTraits", Group = FUNGAL_GROUPS,
         n_otus = sapply(FUNGAL_GROUPS, function(g) sum(ann_f[[g]]))),
  tibble(Tool = "FAPROTAX", Group = names(FAPROTAX_GROUPS),
         n_otus = sapply(FAPROTAX_GROUPS, function(g) sum(ann_p[[g]] > 0))))

kw_tests <- function(long) {
  long %>% group_by(Tool, Group) %>%
    summarise(mean_none = mean(value[Geese == "none"]),
              mean_low  = mean(value[Geese == "low"]),
              mean_high = mean(value[Geese == "high"]),
              p = if (all(value == 0)) NA_real_ else
                    tryCatch(kruskal.test(value ~ Geese)$p.value, error = function(e) NA_real_),
              .groups = "drop") %>%
    group_by(Tool) %>% mutate(padj = p.adjust(p, "BH")) %>% ungroup()
}
tests <- kw_tests(long) %>% left_join(n_otus, by = c("Tool", "Group"))
write.csv(long,  file.path(TAB_DIR, "func_group_abundance.csv"), row.names = FALSE)
write.csv(tests, file.path(TAB_DIR, "func_group_tests.csv"), row.names = FALSE)
print(as.data.frame(tests), digits = 3)

saveRDS(list(long = long, tests = tests, life_comp = life_comp,
             coverage = bind_rows(cov_f, cov_p),
             fungal_groups = FUNGAL_GROUPS, faprotax_groups = names(FAPROTAX_GROUPS)),
        file.path(OUT_DIR, "func_traits.rds"))
message("[ok] results/func_traits.rds")
