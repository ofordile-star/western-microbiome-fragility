# IHAT-GUT gut microbiome analyses: richness, redundancy and network topology

Analysis code, derived summaries and figure scripts for two manuscripts that use the same cohort and the same input tables.

| | Manuscript | Scripts | Question |
|---|---|---|---|
| **A** | *Does gut microbial richness lost with industrialisation matter for infection? A two-direction test in Gambian toddlers* | `00`–`09` | Is lower species richness (and inferred gene-content redundancy) associated with more infection, in both directions: illness leaving lasting loss, and low richness preceding infection? |
| **B** | *Inferred gut microbial network topology does not improve infection prediction beyond species richness in Gambian toddlers* | `10`–`17`, `11b` | Does the structure of an inferred species-association network predict infection beyond richness? |

Both use the **IHAT-GUT** trial cohort: 452 Gambian children aged 6–35 months with a day-85 stool sample (516 at day 1, 408 at day 15), 16S rRNA gene profiles and dated infection records. Manuscript B cites A as relevant background; they share no analyses or figures.

Preprints: A, medRxiv doi:10.64898/2026.10.06.26364910. B, bioRxiv doi:10.64898/2026.12.02.770947.

## Data

All inputs are public.

| File | Source | Used by |
|---|---|---|
| `mb_full.rds`, `Adverse_Events.csv` | Mendeley Data, doi:10.17632/fr5p4cgc7j.2 | A and B |
| `species_cols.rds` | produced by `01_DataPrep.R` | A |
| `r1only_asv_counts.tsv`, `r1only_manifest_used.tsv` | Mendeley Data, doi:10.17632/rb4wd2z7sp.1 | A (script 09, optional) |
| raw 16S rRNA gene reads | European Nucleotide Archive, ERP110905 | not needed to run the code |
| PICRUSt2 reference genomes and KO annotations | github.com/picrust/picrust2 (default bacterial files) | A (script 01_build_similarity) |

## Layout and configuration

All scripts sit in one folder (`scripts/`, or the repository root) with one shared set of helpers: `config.py` and `config.R` (input and output locations), `fr_helpers.R` (manuscript A), `common.py` and `netlib.py` (manuscript B). Place the input files in `data/`, or set `IHAT_DATA` to the folder that holds them.

- **Inputs:** searched in `IHAT_DATA` (or `SI_DATA`), then `data/`, then `Desktop/IHAT_Paper2_RDS`, then the Desktop. `mb_full.rds` and `Adverse_Events.csv` are required. `species_cols.rds` is created by `01_DataPrep.R` and is needed by manuscript A only.
- **Outputs:** `IHAT_OUT` (or `SI_OUT`), default the repository folder, with `derived/`, `results/`, `figures/` and `work/`. Manuscript B pickles are written to `work/` and its tables and figures to `work/out/`.
- Importing `config.py` changes the working directory to `work/`; manuscript A scripts use absolute paths from the config and are unaffected.

## Requirements

- **Python 3** with numpy, pandas, scipy, scikit-learn, statsmodels, patsy, networkx, pyreadr, matplotlib, joblib. Pinned versions in `requirements.txt` (numpy, pandas, scipy, scikit-learn, networkx, pyreadr, joblib): numpy 2.5.3, pandas 3.0.5, scipy 1.18.1, scikit-learn 1.9.1, networkx 3.7, pyreadr 0.5.9, joblib 1.6.0.
- **R** with tidyverse, MASS, broom, effsize, lubridate, openxlsx, pROC and patchwork.

Results can differ in the third decimal place with other library versions. For example, the graphical-lasso network has 440 edges in the reference run and 441 with scikit-learn 1.5.1; this does not change any conclusion.

## Manuscript A: scripts 00–09

Run in numerical order.

| Script | Purpose |
|---|---|
| `00_record_input_checksums.py` | Record the input files used and their SHA-256 checksums |
| `01_DataPrep.R` | Build the analysis-ready R objects from the raw tables (set the two input paths at the top) |
| `01_build_similarity.py` | Species-by-species gene-content similarity from PICRUSt2 reference genomes |
| `02_main_models.R` | Pre-specified analysis: Hill-number diversity, inferred redundancy, whole-follow-up negative binomial models, event timing, richness robustness |
| `02b_species_level_matrix_sensitivity.R` | Sensitivity analysis restricting redundancy to species with species-level genome matches |
| `03_post_sampling.R` | Exploratory analysis of infections after day 85 |
| `04_child_level_data.R` | Child-level table for the figure statistics (contains child identifiers; do not publish) |
| `05_additional_tests.R` | Adjusted richness tests by timepoint, robustness checks, Shannon versus richness, recovery slopes |
| `06_figure_statistics.py` | Effect sizes, species-subset anatomy, burden and recovery tables |
| `07_make_figures.py` | Figures 1–4 and Fig. S1 |
| `08_check_expected.py` | Compare regenerated numbers with the manuscript (exit 0 = all pass) |
| `09_asv_replication.R` | Independent replication of the day-85 richness–infection association with the R1-only ASV table |

## Manuscript B: scripts 10–18

Run in numerical order; `11b` can be run at any point after the inputs are in place.

| Script | Purpose |
|---|---|
| `10_build_child_level.py` | Rebuild the day-85 child-level table (illness group, burden, recency, Hill numbers) |
| `11_global_network.py` | Infer the day-85 species network (graphical lasso on CLR, EBIC), modules, per-child topology features, 20 degree-preserving null networks |
| `11b_alt_networks.py` | **Estimator sensitivity:** repeats the network analysis with SparCC (440 and 880 edges) and Meinshausen–Bühlmann neighbourhood selection (440 edges) matched to the graphical-lasso edge count; produces Supplementary Table S9 |
| `12_prediction.py` | Cross-validated prediction: covariates, richness, Hill numbers, network features, CLR principal components; null-network control and likelihood-ratio tests |
| `13_group_states_transitions.py` | Never-ill versus ill networks (size- and richness-matched, permutation null), community states, dip tests, within-child transitions |
| `14_hysteresis_keystone.py` | Hysteresis, PERMANOVA with and without richness residualisation, *P. stercorea* keystone and knock-out analyses |
| `15_make_figure.py` | AUC comparison figure |
| `16_check_expected.py` | Compare regenerated numbers with those reported (exit 0 = all pass) |
| `17_make_manuscript_figures.py` | Manuscript Figures 1 and 2 (needs steps 10–14) |
| `18_information_baselines.py` | Exploratory, post hoc supplement. Measures information about infection as held-out log-loss reduction (bits per child) relative to a prevalence-only model, at D1, D15 and D85. Compares covariates plus richness with all-species additive ridge (nested CV) and with boosting at depth 1 (additive) versus depth 2 (pairwise interactions) to test non-additivity. Needs only step 10 (no network). Writes `out/information_baselines.csv`; `SI_REPS` sets the number of CV repeats (default 10) |

### Estimator sensitivity (`11b_alt_networks.py`)

It rebuilds the day-85 network from the same inputs as scripts 10–12 and compares it with the two alternative estimators. Per-child features, covariates, repeated five-fold cross-validation, bootstrap intervals and degree-preserving null networks follow script 12.

    python 11b_alt_networks.py           # inputs from config.py; writes <WORK>/out/network_estimators/
    python 11b_alt_networks.py --mb mb_full.rds --ae Adverse_Events.csv --out results_network_estimators

Outputs: `network_estimator_results.csv` (Supplementary Table S9) and `network_overlap.json` (edge counts and Jaccard overlap with the graphical-lasso network). The script stops if the data do not match the main analysis (452 children, 488 species columns). `--quick` is a smoke test only. Empirical null p values are redrawn each run and vary slightly.

## Earlier synthesis (scripts 18b–22)

`18b_EcologyTables_MASTER.R` and `19`–`22_Paper_Fig*.R` build the tables and figures of an earlier synthesis manuscript, *Tipping points in gut ecology: a hidden resilience deficit in industrialised microbiomes* (https://doi.org/10.21203/rs.3.rs-9981104/v1), which combined the IHAT-GUT cohort with astronaut microbiome data and resilience theory. They are retained for transparency and are not needed to reproduce manuscripts A or B.

## Notes

- Seeds are fixed throughout.
- The analyses are exploratory; the manuscripts report them as such, with intervals rather than significance alone.
- Competing interest: the author is founder and chief executive officer of Stercora Biosciences Inc., which is developing *Prevotella stercorea* as a live biotherapeutic. The code and data here do not establish a therapeutic effect.
- A Zenodo archive with a DOI will be created on acceptance.
