# URIMI urine study: statistical analysis code

R code for the analyses in:

> Valido E, et al. *Subclinical urinary inflammation and bacteriome profiles in asymptomatic males with spinal cord injury: a cross-sectional study.*

The script compares the quantitative urinary bacteriome (full-length 16S rRNA nanopore sequencing with spike-in quantification) and urinary and plasma Olink Target 48 proteins between asymptomatic non-SCI males, SCI males without significant bacteriuria (SCIa) and SCI males with significant bacteriuria (SCIb). It produces every table and figure reported in the manuscript and its Supplements 1 and 2, and nothing else.

## Contents

| File | Description |
| --- | --- |
| `URIMI_script_publication.R` | Complete analysis, run top to bottom. The header maps each manuscript and supplement item to the file that produces it. |
| `README.md` | This file. |
| `Data.xlsx` | The study's bacteriome data, with dummy clinical, protein and LOD sheets so that the script runs (see Data availability). |
| `.gitignore` | Keeps data files other than `Data.xlsx`, and the output folder, out of the repository. |
| `LICENSE` | MIT License for the code. |

## Data availability

The data are shared in two parts.

1. **Bacteriome data, open, in this repository.** The `control`, `sample` and `species` sheets of `Data.xlsx` are the study's bacterial data.
2. **Clinical and protein data, available on request.** The `meta`, `urine`, `plasma`, `urine_LOD` and `plasma_LOD` sheets in this repository are **dummy data** with the same layout, so that the script runs end to end; results from them are not the published ones. The real sheets are available from the corresponding author (see Contact) upon reasonable request.

To reproduce the published results, replace the five dummy sheets in `Data.xlsx` with the real sheets.

| Sheet of `Data.xlsx` | Content |
| --- | --- |
| `meta` | Clinical data, one row per participant (`UI`) (dummy here) |
| `control`, `sample` | Bacterial cells/mL per species, non-SCI and SCI pellets (study data) |
| `species` | Taxonomy and Gram stain per species (study data) |
| `urine`, `plasma` | Olink concentrations (dummy here), pg/mL: column `UI` plus one column per protein; a blank or `NA` cell has no value |
| `urine_LOD`, `plasma_LOD` | Run-specific below-LOD flags (dummy here): column `UI` plus one column per protein; `TRUE` = below LOD, `FALSE` = above, `NA` = no value; no blank cells |

Below-LOD status comes only from the LOD flags. A protein value flagged `TRUE` is kept as reported; a cell with no value flagged `TRUE` is set to half the protein's lowest measured value; a cell flagged `NA` is missing. The script stops if an LOD sheet has blank cells.

## Requirements

R 4.4.2 was used for the published results, with vegan 2.7-3, MASS 7.3-61, robustbase 0.99-7, car 3.1-5, ppcor 1.1, logistf 1.26.1, Maaslin2 1.20.0, isotree 0.6.1-5, ggplot2 4.0.4 and patchwork 1.3.2. The script installs missing CRAN and Bioconductor packages on first run. Package versions of each run are written to `publication/sessionInfo.txt`.

## How to run

1. Put `Data.xlsx` and `URIMI_script_publication.R` in one folder.
2. Start a fresh R session in that folder (or `setwd()` to it).
3. Run `source("URIMI_script_publication.R")`.

All results are written to `publication/`:

| Folder | Content |
| --- | --- |
| `publication/tables/main`, `publication/figures/main` | Table 1 and Figures 2 to 6 of the manuscript, and the tables behind them |
| `publication/tables/supplementary`, `publication/figures/supplementary` | Supplement 1 (Tables S1 to S24) and Supplement 2 (Figures S1 to S13) |
| `publication/qc` | Below-LOD and missing counts per protein (Tables S1 and S2) |
| `publication/results_tables.xlsx` | Main tables in one workbook, rounded for reading |
| `publication/manifest.csv` | Every file written |

PERMANOVA uses 99,999 permutations (`n_perm` in the settings block), so a full run takes about 15 to 30 minutes. Random seeds are fixed, so results are reproducible.

## Use of AI

The large language model Claude (Anthropic) was used to help write the analysis code. The authors reviewed and verified all code and results.

## License

The code is licensed under the MIT License (see `LICENSE`). The bacteriome data in `Data.xlsx` (sheets `control`, `sample` and `species`) are licensed under the Creative Commons Attribution-NonCommercial 4.0 International License (CC BY-NC 4.0, https://creativecommons.org/licenses/by-nc/4.0/). The clinical and protein data are not under an open license.

## Contact

Ezra Valido (ezra.valido@paraplegie.ch)
