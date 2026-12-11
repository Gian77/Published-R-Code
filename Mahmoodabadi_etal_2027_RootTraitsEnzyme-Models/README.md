# 📘 Code for Mahmoodabadi et al.

## **Title:** "Vegetation history shape the association of root cell-wall chemistry with cellulolytic and xylanolytic enzyme activity across multiple sorghum genotypes"
<!-- TODO before publishing: update the title if it changes in the final version -->

## 📖 Citation (unpublished)

**Authors:** Majid Mahmoodabadi, Gian Maria Niccolò Benucci, Sang-Jin Kim, Andrey Guber, Alexandra Kravchenko, Federica Brandizzi

Corresponding author: Alexandra Kravchenko (kravche1@msu.edu)

## **Journal:** _TODO — journal, status and DOI once submitted/accepted._

**Status:** Unpublished. To use this code, please contact the corresponding author.

---

## 🔬 What this is

This repository contains the R code supporting all analyses, figures, and tables of the manuscript. The study investigates how 16 root traits of four bioenergy sorghum genotypes relate to five hydrolytic enzyme activities and two eco-enzymatic stoichiometry indices following a 30-day incubation of fine and coarse roots in soils from restored prairie and switchgrass monoculture systems (Mahmoodabadi et al., 2026, GCB Bioenergy). Linear mixed models test trait–enzyme associations and whether these depend on soil vegetation history or root size. Complementary analyses include robustness checks, principal component and redundancy analyses, exploratory multi-scale analysis, and leave-one-genotype-out machine learning (elastic net, random forest, and TabPFN-3.5). Mixed models and permutation tests account for the paired incubation design, while the interpretation of root-size effects acknowledges their confounding with incubation phase.

> **Design note:** 21 of the 22 root samples were incubated in both soils, so the two incubations
> of a root sample share their chemistry. Every mixed model therefore has a root-sample random
> intercept, and every permutation test moves the two incubations of a root sample together, or
> permutes within them. Fine and coarse roots were incubated in two separate phases, so root size is
> confounded with incubation phase.

---

## 📂 Repository Structure

```
├── code
│   ├── 01_prepare_data.R       raw data -> 43 incubations, 22 root samples, 16-trait decorrelated set
│   ├── 02_trait_models.R       Q1-Q3 mixed models (lme4, Kenward-Roger), BH-FDR, residual checks
│   ├── 03_q2_robustness.R      robustness of the trait x soil-history interactions
│   ├── 04_pca.R                PCA of the 16 traits and of the cell-wall traits; root-sample-level checks
│   ├── 05_residuals.R          residuals for the graphical diagnostics
│   ├── 06_rda.R                design-factor (partial) redundancy analyses
│   ├── 07_multiscale.R         exploratory associations at several levels + family-wise permutation tests
│   ├── 08_ml_benchmark.R       leave-one-genotype-out benchmark (elastic net, random forest, baselines)
│   ├── 09_ml_tabpfn.R          TabPFN-3.5 on the same folds
│   ├── 10_ml_permutation.R     label-permutation tests of the LOGO R²
│   ├── 11_ml_summary.R         Table 2, permutation p-values, selection-adjusted p and BH q
│   ├── 12_figures.R            Figs 1-5 and S1-S4 (figure drawing only)
│   ├── install_packages.R      CRAN (+ GitHub) installs
│   └── run_all.R               runs every step above, in order
├── datasets
│   ├── sorghum_roots.csv       raw data: root-amended incubations and no-root controls
│   └── ml_results              machine-learning scores used in the paper (08-10 output)
│       ├── benchmark_scores.rds        elastic net, random forest, baselines; per held-out genotype and seed
│       ├── tabpfn_scores.rds           TabPFN-3.5; per held-out genotype and random state
│       └── perm_{tuned,tabpfn}_*.rds   200 permutations per test, in chunks of 10
├── functions
│   ├── 00_setup.R              paths, constants, labels, figure style
│   ├── ml_setup.R              mlr3 task builder, LOGO folds, learners
│   └── learner_tabpfn.R        mlr3 learner wrapping the TabPFN regressor (reticulate)
├── misc
├── LICENSE
└── README.md
```

`results/` (tables as CSV, intermediate `.rds`) and `figures/` (PDF and 600-dpi PNG) are created when
the scripts run and are not tracked.

**`datasets/sorghum_roots.csv`** has one row per incubation, 80 rows:
- 64 root-amended incubations: 4 genotypes × 2 root sizes × 2 soils × 4 replicates.
- 16 no-root controls (`Genotype = Ctl`).
- 21 root-amended rows lack one or more measurements. `01_prepare_data.R` keeps the 43 complete cases.

Columns used:
- **Design:** `Genotype` (MLG-Br1, MLG-Br2, MLG-Sb, VC, Ctl), `Rootsize` (Fine_roots, Coarse_roots), `System` (Prairie, Switchgrass), `Rep`.
- **Enzyme activities:** `B.Glucosidase`, `Chitinase`, `Xylanase`, `Cellobiohydrolase`, `Phosphatase`, in nmol g⁻¹ soil h⁻¹.
- **Stoichiometry indices:** `Vector_Length`, `Vector_Angle`.
- **Root morphology:** `Root_Length_mm`, `Average_Root_Diameter_mm`, `Root_Volume_mm3`, `Root_Surface_Area_mm2`, `Root_Tissue_Density_RTD_gcm3`, `Specific_Root_Length_SRL_mg`.
- **Root chemistry:** `Carbon`, `Nitrogen`, `Soluble_Glucose`, `Soluble_Sucrose`, `Soluble_Sugars`, `Starch`, `Lignin`, `MLG`.
- **Cell-wall chemistry:** `Rhamnose`, `Fucose`, `Arabinose`, `Xylose`, `Mannose`, `Galactose`, `N.Glucose`, `Crystalline_Cellulose`.

Columns not used: `N.*` enzyme columns, `CN_Ratio`, `Ara_Xyl`, `SS_Lignin`.

---

## 🚀 Clone and Use

```bash
# clone the main repo
git clone https://github.com/Gian77/Published-R-Code.git

# get only the desired subrepo
svn export https://github.com/Gian77/Published-R-Code/tree/master/Mahmoodabadi_etal_2027_RootTraitsEnzyme-Models

Rscript code/install_packages.R    # first time only
Rscript code/run_all.R             # the whole pipeline (machine-learning scores from datasets/ml_results)
Rscript code/02_trait_models.R     # or any single step, after 01
```

Paths are resolved from the location of the script, so there is nothing to edit and no working
directory to set. Running a chunk at a time inside an IDE works too, as long as this folder is the
working directory (or `ROOTENZ_PROJ_DIR` points at it).

**Run order.**
- `01` builds the analysis data.
- `02` must run before `03`, `07` and `12`.
- `04`, `05` and `06` need only `01`.
- `11` needs the machine-learning scores. These are the copies in `datasets/ml_results`, or a fresh run of `08`–`10` written to `results/ml`; a fresh run is used when present.
- `12` only draws figures, from the outputs of `02`–`07` and `11`.

**Slow steps.**
- `07_multiscale.R`: 500 permutations × 112 pairs × 5 models. About 15 min on 24 cores; set `NCORES`.
- `06_rda.R`: about 9,999 permutations per test, which takes minutes.
- The machine-learning refits are much slower:
  - `08`: about 1 h on 4 cores.
  - `09`: TabPFN-3.5 on CPU.
  - `10`: 200 permutations × 3 nulls × 7 responses × 4 folds per learner, which is many CPU hours. The script can be split into chunks (`CHUNK`, `PERMS_PER_TASK`), for example as SLURM array tasks. Each permutation has its own seed, so chunking does not change the result. Run it once with `MODE=tuned` (elastic net and random forest) and once with `MODE=tabpfn`.
  - `RUN_ML=1 Rscript code/run_all.R` includes `08`–`10`.

**TabPFN-3.5** (`09`, `10` with `MODE=tabpfn`) runs in Python through `reticulate`:

```bash
pip install tabpfn==9.2.0                         # ModelVersion V3_5, checkpoint tabpfn-v3.5-20260909
export RETICULATE_PYTHON=/path/to/python          # the interpreter with tabpfn installed
export TABPFN_TOKEN=...                           # TabPFN licence token (or put it in ~/.tabpfn_token)
```

---

## 🖼️ Figures

| Manuscript figure | Built by | File in `figures/` |
|---|---|---|
| Fig. 1 — trait effects within soil history and root size (Q1) | `02` → `12` | `Fig1_trait_effects` |
| Fig. 2 — trait × soil-history interactions (a), cell-wall slopes per soil (b), xylose and mannose vs activity (c) | `02`, `03` → `12` | `Fig2_trait_x_soil_history` |
| Fig. 3 — trait × root-size interactions (Q3) | `02` → `12` | `Fig3_trait_x_root_size` |
| Fig. 4 — associations with fine and coarse roots together (a) and all incubations together (b) | `07` → `12` | `Fig4_trait_associations_pooled` |
| Fig. 5 — leave-one-genotype-out predictive performance | `08`–`11` → `12` | `Fig5_ML_TabPFN_benchmark` |
| Fig. S1 — correlations among the 22 root traits | `01` → `12` | `FigS1_trait_correlations` |
| Fig. S2 — residual diagnostics | `05` → `12` | `FigS2_residuals` |
| Fig. S3 — PCA of the 16 traits | `04` → `12` | `FigS3_PCA_traits` |
| Fig. S4 — permutation null distributions of the LOGO R² | `10`, `11` → `12` | `FigS4_ML_permutation` |

Each figure is written as `.pdf` and as a 600-dpi `.png`.

## 📋 Tables

| Manuscript table | Result file(s) in `results/tables/` (script) |
|---|---|
| Table 2 — LOGO R², gains and permutation p | `ml_summary_table.csv`, `ml_selection_adjusted_p.csv`, `ml_performance_seed_mean.csv` (`11`) |
| Table S2 — redundancy analyses | `rda_design_tests.csv`, `rda_mlg_genotype.csv`, `rda_enzymes_paired_permutation.csv` (`06`) |
| Table S4a, b, c — full Q1, Q2, Q3 results | `q1_trait_effects.csv`, `q2_soil_interaction.csv`, `q3_size_interaction.csv`, `trait_range_by_size.csv` (`02`) |
| Table S5 — residual diagnostics | `model_checks.csv` (`02`), `residual_group_sd.csv` (`05`) |
| Table S6 — robustness of the xylose and mannose × soil-history interactions | `q2_*.csv` (`03`) |
| Table S7 — cell-wall trait slopes in each soil | `q2_soil_interaction.csv` (`02`) |

Other results quoted in the text are also in `results/tables/`:
- the multi-scale analysis and its family-wise p-values: `scales_*.csv` (`07`);
- the PCA: `pca_*.csv` (`04`);
- the Q1 sensitivity analysis within genotypes: `q1_sensitivity_genotype.csv` (`02`);
- the checks with one row per root sample: `root_sample_level_checks.csv` (`04`).

Tables 1, S1 and S3 are not computed.

---

## 📊 Statistics

- **Data:**
  - 43 root-amended incubations with complete measurements (no imputation), from 22 root samples (11 fine, 11 coarse).
  - Traits are z-scored over the 43 incubations; slopes are per 1 SD of the trait.
  - The 16-trait set is the 21 traits of the earlier study screened at |r| > 0.9 (`caret::findCorrelation`; trait matrix only, done once), plus MLG.
- **Mixed models:**
  - `lme4` REML fits with a root-sample random intercept and the four soil history × root-size group means as fixed effects.
  - Kenward–Roger F tests and adjusted covariance (`pbkrtest`).
  - Benjamini–Hochberg FDR within each question over the 112 tests (q < 0.05 supported, q < 0.10 suggestive).
  - Q3 slopes are flagged as low-information when the within-root-size SD of a trait is below 50% of its overall SD.
- **Robustness:**
  - Leave-one-genotype-out and leave-one-root-sample-out refits.
  - Genotype × soil history and trait × root size adjustments.
  - A field-block random effect and a source-plant random effect.
  - A log-transformed response and unequal residual variances (`nlme::varIdent`).
  - Separate fits within each root size.
  - The trait × soil history × root size interaction.
- **RDA:**
  - `vegan::rda` on z-scored matrices, 9,999 permutations.
  - Root traits with one row per root sample.
  - The enzyme RDA repeated with permutations that respect the pairing (`permute::how`).
- **Multi-scale analysis:** BH-FDR within each level; family-wise max-|t| permutation test (500 permutations of the trait profiles among root samples).
- **Machine learning:**
  - `mlr3`, outer leave-one-genotype-out folds; genotype is never a predictor.
  - Elastic net (`glmnet`): random search over α and λ with genotype-grouped inner folds.
  - Random forest (`ranger`): 1,000 trees, minimum node size 5, mtry = 1/3 of the predictors.
  - TabPFN-3.5: untuned.
  - R² = 1 − Σ(y − ŷ)² / Σ(y − ȳ)², with ȳ the mean of the held-out genotype, averaged over the 4 folds and then over 5 seeds.
  - Permutation tests permute the training responses (free; within soil history × root size; within root size for the control-referenced responses), refit, and score the unchanged held-out responses: p = (1 + #null ≥ observed)/201.

All randomness is seeded (benchmark seeds 1–5; one seed per permutation; `set.seed` in the RDA, residual and
multi-scale scripts), so reruns with the package versions below reproduce the shipped results.

---

## 💻 Environment

Results were produced on the MSU ICER HPCC with R 4.5.2 (conda) and these package versions:

| package | version |
|---|---|
| R | 4.5.2 |
| data.table | 1.18.4 |
| lme4 | 2.0-1 |
| pbkrtest | 0.5.5 |
| vegan | 2.7-5 |
| permute | 0.9-10 |
| caret | 7.0-1 |
| ggplot2 | 4.0.3 |
| patchwork | 1.3.2 |
| ggrepel | 0.9.8 |
| ggdendro | 0.2.0 |
| mlr3 | 1.7.1.9000 |
| mlr3learners | 0.15.0.9000 |
| mlr3pipelines | 0.11.0-9000 |
| mlr3tuning | 1.6.0.9000 |
| mlr3extralearners | 1.5.2.9000 |
| paradox | 1.0.1-9000 |
| glmnet | 5.0 |
| ranger | 0.18.0 |
| future | 1.70.0 |
| reticulate | 1.47.0 |
| Python tabpfn | 9.2.0 (TabPFN-3.5, checkpoint tabpfn-v3.5-20260909) |

The mlr3 packages were development versions from GitHub (`mlr-org`).

The PNG figures are drawn with the base-R `png()` device (`type = "cairo"`), not with `ragg`, which
anti-aliases text slightly differently. With the versions above, `12_figures.R` reproduces the
published figures pixel for pixel.
