# =====================================================================================================
# URIMI_script_publication.R
# URIMI urine study: urinary microbiome, urinary and plasma proteins in men with and without spinal
# cord injury (SCI). Statistical analyses for the manuscript.
#
# Authors:      Ezra Valido, Simona Capossela, Alexander Stacul, Alessandro Bertolo, Jörg Krebs,
#               Jürgen Pannek, Jivko Stoyanov
# Contact:      ezra.valido@paraplegie.ch
# Repository:   https://github.com/emvalido/URIMI_urine_analysis
# License:      code MIT (LICENSE); bacteriome data CC BY-NC 4.0
# Citation:     <manuscript citation or DOI, once available>
# Tested with:  R 4.4.2; package versions of each run are written to publication/sessionInfo.txt
#
# Data availability: the data are shared in two parts. The bacteriome sheets of Data.xlsx (control, sample,
# species) are the study's bacterial data, open in this repository. The clinical and protein sheets (meta,
# urine, plasma, urine_LOD, plasma_LOD) in this repository are DUMMY data with the same layout, so that the
# script runs end to end; their results are not the published ones. The real sheets are available from the
# corresponding author upon reasonable request. To reproduce the published results, replace the five dummy
# sheets with them.
# Sheets of Data.xlsx:
#   meta                clinical data, one row per participant (UI)
#   control, sample     bacterial cells/mL per species (non-SCI and SCI pellets), species sheet: taxonomy, Gram
#   urine, plasma       Olink protein concentrations, pg/mL (column UI + one per protein; blank or NA = no value)
#   urine_LOD,          run-specific below-LOD flags (column UI + one per protein; TRUE / FALSE / NA,
#   plasma_LOD          no blank cells)
# Results are written to publication/ (not part of the repository).
# =====================================================================================================
#
# Produces only the results reported in the manuscript and its Supplements 1 and 2 (map below).
#
# Run top to bottom in a fresh R session from a folder that holds the input files above;
# results go to ./publication. Settings (n_perm, lod_max_share, ...) are in the setup block.
#
# Manuscript item                         Output (publication/tables or /figures)
# Figure 1, participant flow              counts printed by Analysis 0 (n per analysis set and group)
# Table 1                                 Table1_manuscript.csv; A0_table1.csv (all values), A0_table1_p.csv (p-values)
# Figure 2 (urinary bacteriome)           Fig_A1_bacteriome.png; A1_load_alpha.csv, A1_permanova.csv,
#                                         A1_da_wilcoxon_family.csv, A1_da_lm_family.csv (adjusted models)
# Figure 3 (urinary proteins, modules)    Fig_A2_urine_proteins.png; A2_urine_proteins.csv, A2_urine_permanova.csv,
#                                         A2b_module_membership.csv, A2b_module_contrasts.csv
# Figure 4 (excluded urinary proteins)    Fig_A3_logistic_OR.png; A3_logistic_report.csv
# Figure 5 (clinical and blood correlates) Fig_A4_clinical.png; A4_variance_explained.csv, A4_feature_associations.csv
# Figure 6 (atypical protein profiles)    Fig_A5_isolation_forest.png; A5_anomaly_scores.csv, A5_outlier_share.csv,
#                                         A5_contrasts.csv, A5_outlier_adjusted.csv, A5_bacteriuria.csv, A5_plasma.csv
#
# Supplement 1 (tables)
#   S1-S2 Olink panels, kept per fluid    A0_urine_LOD_missing_by_protein.csv, A0_plasma_LOD_missing_by_protein.csv
#   S3 species alpha diversity            A1_alpha_species.csv
#   S4 PERMANOVA, family and species      A1_permanova.csv, A1_permanova_species.csv
#   S5 taxa with q < 0.05                 A1_da_wilcoxon_family.csv, A1_da_wilcoxon.csv, A1_da_lm_family.csv,
#                                         A1_da_lm_age.csv (also A1_da_presence.csv, A1_da_maaslin2.csv: Results text)
#   S6-S7 protein concentrations          A0_protein_summary.csv
#   S8 urinary proteins                   A2_urine_proteins.csv, A2_urine_proteins_nonnormalized.csv
#   S9 modules                            A2b_module_membership.csv, A2b_module_contrasts.csv
#   S10 protein sensitivity analyses      A2_urine_proteins_bacteriome_subset.csv, _no_median_imputation.csv,
#                                         _nonnormalized.csv, _robust.csv; A2_sensitivity_agreement.csv,
#                                         A2_exclusion_rule_comparison.csv (Results text)
#   S11 excluded urinary proteins         A3_logistic_report.csv
#   S12 species composition vs variables  A4_variance_explained_species.csv
#   S13 proteins vs clinical variables    A4_feature_associations.csv, A4_feature_associations_sensitivity.csv
#   S14 collinearity                      A4_clinical_vif.csv, A4_clinical_collinearity.csv
#   S15 load vs modules                   A4b_load_modules.csv, A4b_load_proteins.csv, A4b_bacterial_groups.csv
#   S16-S18 group differences and load    A4b_contrast_attenuation.csv
#   S19 load sensitivity analyses         A4b_load_sensitivity.csv, A4b_load_robust.csv
#   S20 family load vs modules            A4b_families_modules.csv
#   S21 anomaly scores                    A5_anomaly_scores.csv, A5_outlier_share.csv, A5_contrasts.csv,
#                                         A5_outlier_adjusted.csv, A5_bacteriuria.csv, A5b_voiding.csv,
#                                         A5_spontaneous_only.csv
#   S22 anomaly-score drivers             A5_drivers.csv
#   S23 plasma proteins vs anomaly score  A5_plasma.csv
#   S24 urine-plasma correspondence       A5c_urine_plasma_matched.csv
#   S25-S26 below LOD and missing         A0_urine_LOD_counts.csv (urine), A0_plasma_LOD_counts.csv (plasma)
#   Plasma group comparisons (Methods)    A5c_plasma_proteins.csv
#
# Supplement 2 (figures)
#   S1 Fig_A1_contaminants.png            S8 Fig_A4_collinearity.png
#   S2 Fig_A1_species.png                 S9 Fig_A4_sensitivity.png
#   S3 Fig_A1_sensitivity.png             S10 Fig_A4b_load.png
#   S4 Fig_A2_sensitivity.png             S11 Fig_A5b_voiding.png
#   S5 Fig_A3_excluded_proteins_quantified.png (A3_excluded_proteins_quantified.csv)
#   S6 Fig_A3_plasma_logistic_OR.png (A3_plasma_excluded_proteins_quantified.csv)
#   S7 Fig_A4_species.png                 S12 Fig_A5c_plasma.png
#                                         S13 Fig_A5c_sensitivity.png
#
# Package versions                        sessionInfo.txt

## ===== Setup: install and load packages =====
cran_pkgs <- c("readxl", "dplyr", "tidyr", "tibble", "purrr", "stringr",
               "ggplot2", "ggrepel", "vegan", "car", "ppcor", "patchwork", "logistf", "robustbase")
bioc_pkgs <- c("Maaslin2")

missing_cran <- setdiff(cran_pkgs, rownames(installed.packages()))
if (length(missing_cran) > 0) install.packages(missing_cran)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
missing_bioc <- setdiff(bioc_pkgs, rownames(installed.packages()))
if (length(missing_bioc) > 0) BiocManager::install(missing_bioc, update = FALSE, ask = FALSE)

# Bioconductor first, then tidyverse, so dplyr verbs (select, filter, rename) are not masked
for (p in c(bioc_pkgs, cran_pkgs)) suppressPackageStartupMessages(library(p, character.only = TRUE))
# library() does not move a package that is already attached (e.g. purrr or dplyr loaded at start-up or by
# tidyverse), so a package attached after it here can hide its functions: mixOmics::map hides purrr::map,
# MASS::select (loaded with mixOmics) hides dplyr::select, car::recode hides dplyr::recode. Bind the names
# this script uses to the intended package, whatever the session had loaded before.
map    <- purrr::map
select <- dplyr::select
filter <- dplyr::filter
rename <- dplyr::rename
recode <- dplyr::recode

## ----- Settings -----
set.seed(2026)
data_file       <- "Data.xlsx"         # all inputs, one sheet each: meta, control, sample, species, urine,
                                       # plasma, urine_LOD, plasma_LOD
# urine, plasma: Olink protein concentrations (pg/mL), column UI + one column per protein; a blank or NA cell has
# no value. urine_LOD, plasma_LOD: below LOD per sample and protein, as flagged on each Olink run (the LOD depends
# on the plate, not only on the kit): column UI + one column per protein; TRUE = below LOD, FALSE = above LOD,
# NA = no value from the instrument (no blank cells). A value flagged TRUE that was still reported is kept.
# Optional: vector of participant UIs expected to have plasma data, for a completeness check (NULL = no check).
# Kept out of the public script so that no participant identifiers are published.
plasma_expected_ui <- NULL
out_dir         <- "publication"       # all tables and figures for the manuscript (created if missing)

## ----- Output folders (created on first write) -----
# publication/tables/main               tables cited in the results text
# publication/tables/supplementary      sensitivity and secondary tables
# publication/figures/main              figures for the results section (PNG, 400 dpi)
# publication/figures/supplementary     data-check and sensitivity figures
# publication/qc                        LOD, missingness and normalization checks
# publication/results_tables.xlsx       main tables, one sheet each, rounded (Export block)
# publication/manifest.csv              every file written, plus expected files still missing
main_tables <- c("Table1_manuscript", "A0_table1", "A0_table1_p",                            # Table 1
                 "A1_load_alpha", "A1_permanova", "A1_da_wilcoxon", "A1_da_wilcoxon_family",   # Figure 2
                 "A2_urine_proteins", "A2_urine_permanova",                                    # Figure 3 a, b
                 "A2b_module_membership", "A2b_module_contrasts",                              # Figure 3 c, d
                 "A3_excluded_proteins_quantified", "A3_logistic_report",                      # Figure 4
                 "A4_variance_explained", "A4_feature_associations",                           # Figure 5
                 "A4b_load_modules", "A4b_load_proteins", "A4b_contrast_attenuation", "A4b_bacterial_groups",
                 "A5_outlier_share", "A5_contrasts", "A5_outlier_adjusted", "A5_bacteriuria",  # Figure 6
                 "A5_plasma", "A5b_voiding",
                 "A5c_urine_plasma_matched", "A5c_plasma_proteins")                            # plasma
main_figures <- c("Fig_A1_bacteriome", "Fig_A2_urine_proteins", "Fig_A3_logistic_OR", "Fig_A4_clinical",
                  "Fig_A5_isolation_forest")                                                   # Figures 2-6
qc_outputs <- c("A0_urine_LOD_missing_by_protein", "A0_plasma_LOD_missing_by_protein")

# Path for an output file: the folder follows from its name, so every analysis block
# writes with out_file("<name>.<ext>") and nothing else decides where files go
out_file <- function(name) {
  stem <- tools::file_path_sans_ext(name)
  ext  <- tolower(tools::file_ext(name))
  sub  <- if (stem %in% qc_outputs) "qc"
          else if (ext %in% c("png", "pdf", "svg", "tiff"))
            file.path("figures", if (stem %in% main_figures) "main" else "supplementary")
          else if (ext %in% c("csv", "xlsx"))
            file.path("tables", if (stem %in% main_tables) "main" else "supplementary")
          else "."
  path <- file.path(out_dir, sub, name)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path
}

dilution_factor <- 4 * 140 / 120   # urine Olink assay dilution (~4.67)
lod_max_share   <- 0.25            # primary: drop proteins with >25% of samples below LOD or missing (counted together)
miss_max_share  <- 0.25            # sensitivity: drop only proteins with >25% of samples missing ("NA", not below LOD)
# The exclusion rule and the "reliably quantified" coding are detection-based: below-LOD status comes only from
# the run-specific LOD sheets (urine_LOD, plasma_LOD), per sample and protein. Below-LOD cells
# without a value are set to half the protein's lowest measured value.
prev_min        <- 0.10            # keep species present in >= 10% of samples
n_perm          <- 99999           # permutations for PERMANOVA, Mantel, Procrustes
group_levels    <- c("non-SCI", "SCIa", "SCIb")

## ----- Figure palette and theme (shared by every figure) -----
# Color-blind-safe (Okabe-Ito / Paul Tol). One color per entity, reused in every figure.
grp_cols     <- c(`non-SCI` = "#0072B2", SCIa = "#E69F00", SCIb = "#CC79A7")
sci_cols     <- c(`non-SCI` = "#0072B2", SCI = "#882255")
bact_cols    <- c(no = "#E69F00", yes = "#CC79A7")          # same as SCIa / SCIb
voiding_cols <- c(spontaneous = "#009E73", IC = "#D55E00")
layer_cols   <- c(Bacteriome = "#44AA99", Proteins = "#332288", Plasma = "#AA4499")
set_cols     <- c(`whole cohort` = "gray45", `SCI only` = "#882255", grp_cols)   # Analysis 4 strata use the group colors
sens_cols    <- c(Main = "black", `Non-normalized + log2 creatinine` = "gray55",
                  `+ level, completeness` = "#88CCEE", `No suprapubic` = "#DDCC77")
sig_cols     <- c(`FALSE` = "gray70", `TRUE` = "black")    # q < 0.05 = black
sig_labs     <- c(`FALSE` = "no", `TRUE` = "yes")           # legend text for q < 0.05 keys (not FALSE / TRUE)
# Text marks for q in figures: * q < 0.05, . 0.05 <= q <= 0.1, nothing above
sig_mark     <- function(q) ifelse(!is.na(q) & q < 0.05, "*", ifelse(!is.na(q) & q <= 0.1, ".", ""))
species_base <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
                  "#D55E00", "#CC79A7", "#882255", "#44AA99", "#DDCC77")
species_cols <- function(x) {
  lv <- sort(setdiff(unique(x), "Other"))
  c(setNames(rep_len(species_base, length(lv)), lv), Other = "gray85")
}
scale_fill_div <- function(name = NULL, ...) {        # signed effects, centered on 0
  if (identical(name, "beta")) name <- "\u03b2"           # legends print the Greek letter, not the word "beta"
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, name = name, ...)
}
theme_set(theme_classic(base_size = 9) +
          theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                plot.title = element_text(size = 9), legend.key.size = unit(0.35, "cm")))

# p- and q-values as reported in the manuscript: below 0.001 as "<0.001"; below 0.1 with 2 significant digits;
# otherwise 2 decimals (e.g. <0.001, 0.0014, 0.0080, 0.035, 0.43, 1.00). Used in figure labels and the workbook.
fmt_pq <- function(p) ifelse(is.na(p), NA_character_, ifelse(p < 0.001, "<0.001",
                       ifelse(p >= 0.1, sprintf("%.2f", p), formatC(signif(p, 2), format = "fg", digits = 2, flag = "#"))))
# p in figure labels: "p = 0.0014" but "p < 0.001" (never "p = <0.001")
p_eq <- function(p, sym = "p") { f <- fmt_pq(p); ifelse(startsWith(f, "<"), paste(sym, sub("^<", "< ", f)), paste(sym, "=", f)) }
is_pq_col <- function(nm) grepl("(^|[._ ])(p|q)($|[._ ])|^p\\.value|^q\\.value|(^|[._ ])(p|q)(value|val)", nm) &
                          !grepl("^p_vs_|share|pct|prop", nm)
# Group sizes in figure labels, e.g. "SCIa (41)"; SCI = SCIa + SCIb. n_lab(g) returns a labeling
# function for scales and facets; contrast_lab(g) does the same for contrast names ("SCIa (41) vs non-SCI (81)").
n_lab <- function(g) {
  g   <- as.character(g[!is.na(g)])
  tab <- c(table(g), if (any(g %in% c("SCIa", "SCIb"))) c(SCI = sum(g %in% c("SCIa", "SCIb"))))
  function(l) ifelse(l %in% names(tab), sprintf("%s (%d)", l, as.integer(tab[l])), l)
}
# Composition figures (ordination, shares of load, dominance) can only place samples with bacteria (load > 0),
# but are labeled with the n of the whole bacteriome set, as zero-load samples are part of the analysis;
# zero_load_note() names the zero-load samples per group for the caption
zero_load_note <- function(d) {
  z <- table(factor(as.character(d$group[d$load == 0]), levels = levels(d$group)))
  paste0("Zero-load samples (no bacteria detected, not plotted): ", paste(names(z), z, collapse = ", "))
}
contrast_lab <- function(g) {
  nl  <- n_lab(g)
  lab <- c("SCI vs non-SCI"  = paste(nl("SCI"),  "vs", nl("non-SCI")),
           "SCIa vs non-SCI" = paste(nl("SCIa"), "vs", nl("non-SCI")),
           "SCIb vs SCIa"   = paste(nl("SCIb"), "vs", nl("SCIa")))
  function(l) ifelse(l %in% names(lab), lab[l], l)
}

# Strip plot with the n per group in the axis labels (counted from the rows with a value, or from n_from);
# n_text = TRUE writes the n under each strip instead, for faceted plots whose n differ between panels
strip_plot <- function(d, x, y, ylab, cols = grp_cols, n_from = NULL, n_text = FALSE) {
  xv <- rlang::as_name(rlang::enquo(x)); yv <- rlang::as_name(rlang::enquo(y))
  if (is.null(n_from)) n_from <- d[[xv]][!is.na(d[[yv]])]
  p <- ggplot(d, aes({{ x }}, {{ y }}, color = {{ x }})) +
    geom_jitter(width = 0.15, height = 0, size = 1, alpha = 0.6) +
    stat_summary(fun = median, fun.min = median, fun.max = median, geom = "crossbar",
                 width = 0.5, color = "black", linewidth = 0.4) +
    scale_color_manual(values = cols, guide = "none") + labs(x = NULL, y = ylab)
  if (n_text) p + stat_summary(fun.data = function(v) data.frame(y = -Inf, label = sprintf("(%d)", length(v))),
                               geom = "text", vjust = -0.5, size = 2.5, color = "black")
  else p + scale_x_discrete(labels = n_lab(n_from))
}

# Save each panel of a multi-panel figure as its own file, in a folder named after the figure:
# publication/figures/<main|supplementary>/<figure>/<figure>_<letter>.png. Letters match the panel tags in
# the combined figure; default 3.6 x 3.2 in, `sizes` overrides per panel, e.g. list(d = c(7.2, 3.6)).
save_panels <- function(name, panels, sizes = list(), width = 3.6, height = 3.2, dpi = 400) {
  stem <- tools::file_path_sans_ext(name)
  dir  <- file.path(dirname(out_file(name)), stem)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  for (lt in names(panels)) {
    wh <- if (!is.null(sizes[[lt]])) sizes[[lt]] else c(width, height)
    ggsave(file.path(dir, sprintf("%s_%s.png", stem, lt)), panels[[lt]],
           width = wh[1], height = wh[2], dpi = dpi)
  }
  invisible(dir)
}

## ----- Helpers -----
# The three planned contrasts, always in this order
contrast_sets <- list("SCI vs non-SCI"  = group_levels,
                      "SCIa vs non-SCI" = c("non-SCI", "SCIa"),
                      "SCIb vs SCIa"   = c("SCIa", "SCIb"))
contrast_term <- c("SCI vs non-SCI" = "SCI", "SCIa vs non-SCI" = "group", "SCIb vs SCIa" = "group")
# Contrast labels carry no number, so tables and figures keep the fixed order through a factor
ord_contrast <- function(x) factor(x, levels = names(contrast_sets))

# One outcome, three contrasts: estimate, 95% CI (Wald), p
run_contrasts <- function(y, dat, covars = "Age", family = gaussian()) {
  covars <- union(covars, "voiding")   # voiding is always adjusted for
  dat$.y <- y
  fit <- function(rhs, d) glm(reformulate(rhs, response = ".y"), data = d, family = family)
  pull_term <- function(m, term, label) {
    co <- summary(m)$coefficients
    if (!term %in% rownames(co))    # term not estimable (constant outcome or no variation): NA row
      return(tibble(contrast = label, estimate = NA_real_, conf.low = NA_real_,
                    conf.high = NA_real_, p.value = NA_real_, n = nobs(m)))
    ci <- confint.default(m)
    out <- tibble(contrast = label, estimate = co[term, 1],
                  conf.low = ci[term, 1], conf.high = ci[term, 2],
                  p.value = co[term, 4], n = nobs(m))
    if ("log2_crea" %in% rownames(co))   # raw-value models: report the log2 creatinine term too
      out <- mutate(out, crea.estimate = co["log2_crea", 1], crea.conf.low = ci["log2_crea", 1],
                    crea.conf.high = ci["log2_crea", 2], crea.p.value = co["log2_crea", 4])
    out
  }
  m1 <- fit(c("SCI", covars), dat)
  m2 <- fit(c("group", covars), dat)
  m3 <- fit(c("group", covars), mutate(dat, group = relevel(group, ref = "SCIa")))
  bind_rows(pull_term(m1, "SCISCI", "SCI vs non-SCI"),
            pull_term(m2, "groupSCIa", "SCIa vs non-SCI"),
            pull_term(m3, "groupSCIb", "SCIb vs SCIa")) |>
    mutate(contrast = ord_contrast(contrast))
}

# Benjamini-Hochberg within each contrast
add_fdr <- function(res) res |> group_by(contrast) |>
  mutate(q.value = p.adjust(p.value, "BH")) |> ungroup()

# PERMANOVA (marginal) + dispersion test for each contrast on a distance object
permanova_contrasts <- function(dist_obj, dat, covars = "Age") {
  covars <- union(covars, "voiding")
  dm <- as.matrix(dist_obj)
  map_dfr(names(contrast_sets), function(cn) {
    keep <- dat$group %in% contrast_sets[[cn]]
    d    <- droplevels(dat[keep, ])
    dd   <- as.dist(dm[keep, keep])
    term <- contrast_term[[cn]]
    a    <- adonis2(reformulate(c(term, covars), response = "dd"), data = d,
                    by = "margin", permutations = n_perm)
    bd   <- anova(betadisper(dd, d[[term]]))
    tibble(contrast = cn, n = sum(keep), R2 = a[term, "R2"], F = a[term, "F"],
           p.value = a[term, "Pr(>F)"], dispersion.p = bd[["Pr(>F)"]][1])
  }) |> mutate(contrast = ord_contrast(contrast))
}

# Firth's penalized logistic regression for the three contrasts (logistf): finite estimates even where a
# group is all quantified or all below LOD (separation); profile-likelihood 95% CI and likelihood-ratio p.
# Same model layout as run_contrasts(): SCI vs non-SCI from y ~ SCI + covars, the group contrasts from
# y ~ group + covars (reference non-SCI, then SCIa). Voiding is always adjusted for.
firth_contrasts <- function(y, dat, covars = "Age") {
  covars <- union(covars, "voiding")
  dat$.y <- y
  dat <- dat[complete.cases(dat[, c(".y", "SCI", "group", covars)]), ]
  fit <- function(rhs, d) logistf::logistf(reformulate(rhs, ".y"), data = d)
  pull_term <- function(m, term, label)
    tibble(contrast = label, estimate = unname(coef(m)[term]), conf.low = unname(m$ci.lower[term]),
           conf.high = unname(m$ci.upper[term]), p.value = unname(m$prob[term]), n = m$n)
  bind_rows(pull_term(fit(c("SCI", covars), dat), "SCISCI", "SCI vs non-SCI"),
            pull_term(fit(c("group", covars), dat), "groupSCIa", "SCIa vs non-SCI"),
            pull_term(fit(c("group", covars), mutate(dat, group = relevel(group, ref = "SCIa"))),
                      "groupSCIb", "SCIb vs SCIa")) |>
    mutate(contrast = ord_contrast(contrast))
}

# Excluded proteins (Analysis 3): is each value quantified (1, at or above LOD) or below LOD (0)?
# Firth logistic regression for the three contrasts (firth_contrasts(): age, voiding and any covars).
# separation = TRUE where a group in the contrast is all quantified or all below LOD: the Firth OR is finite
# but imprecise there. Fisher's exact test (unadjusted) is kept as a check column (p.fisher).
# "NA" (missing) cells are left out. Odds ratios are for the second group of the contrast vs the first.
detect_contrasts <- function(cl, dat, prots, covars = "Age") {
  if (length(prots) == 0) return(tibble())
  wide <- cl$long |>
    filter(protein %in% prots, status != "missing_other") |>
    mutate(UI = type.convert(.data[[cl$id_col]], as.is = TRUE), quant = as.integer(!below_any)) |>
    dplyr::select(UI, protein, quant) |>
    pivot_wider(names_from = protein, values_from = quant)
  d <- inner_join(dplyr::select(dat, UI, group, SCI, all_of(union(covars, "voiding"))), wide, by = "UI")
  map_dfr(prots, function(p) {
    y <- d[[p]]
    lr <- tryCatch(suppressWarnings(firth_contrasts(y, d, covars)),
                   error = function(e) tibble(contrast = ord_contrast(names(contrast_sets)), estimate = NA_real_,
                                              conf.low = NA_real_, conf.high = NA_real_, p.value = NA_real_,
                                              n = NA_integer_))
    per <- map_dfr(names(contrast_sets), function(cn) {
      k  <- d$group %in% contrast_sets[[cn]] & !is.na(y)
      g  <- droplevels(factor(d[[contrast_term[[cn]]]][k]))
      sh <- tapply(y[k], g, mean)
      tibble(contrast = ord_contrast(cn), n_1 = sum(g == levels(g)[1]), n_2 = sum(g == levels(g)[2]),
             quant_share_1 = unname(sh[1]), quant_share_2 = unname(sh[2]),
             separation = any(sh %in% c(0, 1)),
             p.fisher = tryCatch(fisher.test(table(g, factor(y[k], levels = 0:1)))$p.value,
                                 error = function(e) NA_real_))
    })
    left_join(lr, per, by = "contrast") |>
      mutate(protein = p, p.firth = p.value,
             method = ifelse(is.na(p.firth), "not estimable", "Firth"),
             OR = exp(estimate), OR.low = exp(conf.low), OR.high = exp(conf.high))
  }) |>
    dplyr::select(protein, contrast, n, n_1, n_2, quant_share_1, quant_share_2, OR, OR.low, OR.high,
                  p.firth, p.fisher, separation, method, p.value) |>
    add_fdr()
}

# Pairwise feature-protein models: y ~ x + covariates (+ optional x:group test)
pair_assoc <- function(Y, X, dat, covars, interaction = TRUE) {
  covars <- union(covars, "voiding")
  grid <- expand.grid(y = colnames(Y), x = colnames(X), stringsAsFactors = FALSE)
  map_dfr(seq_len(nrow(grid)), function(i) {
    d <- dat; d$.y <- Y[, grid$y[i]]; d$.x <- X[, grid$x[i]]
    m  <- lm(reformulate(c(".x", covars), ".y"), data = d)
    co <- summary(m)$coefficients
    if (!".x" %in% rownames(co))   # feature constant in this subset (e.g. absent within SCI): no estimate
      return(tibble(y = grid$y[i], x = grid$x[i], estimate = NA_real_, conf.low = NA_real_, conf.high = NA_real_,
                    p.value = NA_real_, n = nobs(m)))
    ci  <- confint(m)
    out <- tibble(y = grid$y[i], x = grid$x[i], estimate = co[".x", 1], conf.low = ci[".x", 1],
                  conf.high = ci[".x", 2], p.value = co[".x", 4], n = nobs(m))
    if (interaction) {
      mi <- lm(reformulate(c(".x * group", setdiff(covars, "group")), ".y"), data = d)
      out$p.interaction <- anova(m, mi)[2, "Pr(>F)"]
    }
    out
  }) |> mutate(q.value = p.adjust(p.value, "BH"))
}

# 95% CI of a Spearman (or partial Spearman) correlation: Fisher z with the Bonett-Wright standard error,
# sqrt((1 + rho^2 / 2) / (n - 3 - k)), where k is the number of covariates partialled out
rho_ci <- function(rho, n, k = 0) {
  se <- sqrt((1 + rho^2 / 2) / (n - 3 - k))
  z  <- atanh(pmin(pmax(rho, -0.9999), 0.9999))
  tibble(conf.low = tanh(z - qnorm(0.975) * se), conf.high = tanh(z + qnorm(0.975) * se))
}
# A ppcor::pcor.test() result as rho, 95% CI, p and n
pcor_row <- function(pt) {
  rho <- unname(pt$estimate)
  bind_cols(tibble(rho = rho), rho_ci(rho, pt$n, pt$gp), tibble(p.value = pt$p.value, n = pt$n))
}

# Voiding within SCI (Analysis 5b)
suprapubic_ui <- NA   # UI of the suprapubic catheter user, for the sensitivity analysis

sci6 <- function(d) d |> filter(SCI == "SCI") |>
  mutate(bacteriuria = factor(bacteria, levels = 0:1, labels = c("no", "yes")))
# Voiding effect (IC vs spontaneous) + voiding x bacteriuria interaction test
voiding_effect <- function(y, dat, covars = c("bacteriuria", "Age"), family = gaussian()) {
  dat$.y <- y
  m  <- glm(reformulate(c("voiding", covars), ".y"), data = dat, family = family)
  mi <- glm(reformulate(c("voiding * bacteriuria", setdiff(covars, "bacteriuria")), ".y"),
            data = dat, family = family)
  co <- summary(m)$coefficients
  ci <- confint.default(m)
  a  <- anova(m, mi, test = if (family$family == "gaussian") "F" else "Chisq")
  out <- tibble(estimate = co["voidingIC", 1], conf.low = ci["voidingIC", 1], conf.high = ci["voidingIC", 2],
                p.value = co["voidingIC", 4], n = nobs(m), p.interaction = a[2, ncol(a)])
  if ("log2_crea" %in% rownames(co))   # raw-value models: report the log2 creatinine term too
    out <- mutate(out, crea.estimate = co["log2_crea", 1], crea.conf.low = ci["log2_crea", 1],
                  crea.conf.high = ci["log2_crea", 2], crea.p.value = co["log2_crea", 4])
  out
}

# Robust regression: sensitivity analysis for every linear model with a continuous outcome that is not
# zero-heavy (proteins, module and anomaly scores, protein ratios, blood markers, load and alpha diversity).
# MM-estimation with robustbase::lmrob, setting "KS2014" (Koller and Stahel 2014; suited to small samples and
# factor covariates). Same outcome, terms and covariates as the linear model; outlying residuals are
# down-weighted, not removed. Estimates with robust Wald 95% CI and p. Outcomes where one value covers more
# than half the rows are skipped (skipped = TRUE): the MM-estimator would fit that value and down-weight the
# rest. Bacterial abundance outcomes are zero-heavy and keep their rank-based tests instead.
rob_tied <- function(y) { y <- y[!is.na(y)]; if (!length(y)) 1 else max(table(y)) / length(y) }
rob_fit  <- function(f, d) tryCatch(suppressWarnings(robustbase::lmrob(f, data = d, setting = "KS2014")),
                                    error = function(e) NULL)
rob_na   <- function(skipped = FALSE) tibble(estimate = NA_real_, conf.low = NA_real_, conf.high = NA_real_,
                                             p.value = NA_real_, n = NA_integer_, converged = FALSE, skipped = skipped)
rob_row  <- function(m, term) {
  co <- if (!is.null(m)) tryCatch(summary(m)$coefficients, error = function(e) NULL)
  if (is.null(co) || !term %in% rownames(co) || !isTRUE(m$converged)) return(rob_na())
  tibble(estimate = co[term, 1], conf.low = co[term, 1] - qnorm(0.975) * co[term, 2],
         conf.high = co[term, 1] + qnorm(0.975) * co[term, 2], p.value = co[term, 4],
         n = length(m$residuals), converged = TRUE, skipped = FALSE)
}
# The three contrasts, as run_contrasts()
rob_contrasts <- function(y, dat, covars = "Age") {
  covars <- union(covars, "voiding")
  dat$.y <- y
  lab <- names(contrast_sets)
  if (rob_tied(y) > 0.5) return(bind_rows(rob_na(TRUE), rob_na(TRUE), rob_na(TRUE)) |>
                                  mutate(contrast = ord_contrast(lab), .before = 1))
  f1 <- reformulate(c("SCI", covars), ".y"); f2 <- reformulate(c("group", covars), ".y")
  bind_rows(rob_row(rob_fit(f1, dat), "SCISCI"),
            rob_row(rob_fit(f2, dat), "groupSCIa"),
            rob_row(rob_fit(f2, mutate(dat, group = relevel(group, ref = "SCIa"))), "groupSCIb")) |>
    mutate(contrast = ord_contrast(lab), .before = 1)
}
# Feature pairs, as pair_assoc() (no interaction test); BH across all pairs
rob_assoc <- function(Y, X, dat, covars) {
  covars <- union(covars, "voiding")
  grid <- expand.grid(y = colnames(Y), x = colnames(X), stringsAsFactors = FALSE)
  map_dfr(seq_len(nrow(grid)), function(i) {
    d <- dat; d$.y <- Y[, grid$y[i]]; d$.x <- X[, grid$x[i]]
    r <- if (rob_tied(d$.y) > 0.5 || length(unique(na.omit(d$.x))) < 2) rob_na(TRUE)
         else rob_row(rob_fit(reformulate(c(".x", covars), ".y"), d), ".x")
    mutate(r, y = grid$y[i], x = grid$x[i], .before = 1)
  }) |> mutate(q.value = p.adjust(p.value, "BH"))
}
# Voiding effect within SCI, as voiding_effect() (no interaction test)
# Agreement of robust and linear models, printed per analysis and subset (q-values where the analysis has them, else p)
robust_log <- tibble()
rob_compare <- function(main, rob, analysis, keys, by = NULL) {
  pick <- function(d, e, q) d |> mutate(.q = if ("q.value" %in% names(d)) q.value else p.value) |>
    dplyr::select(all_of(c(keys, by)), !!e := estimate, !!q := .q)
  j <- inner_join(pick(main, "est_main", "q_main"), pick(rob, "est_rob", "q_rob"), by = c(keys, by))
  s <- j |> group_by(across(all_of(by))) |>
    summarize(analysis = analysis, models = n(), robust_fitted = sum(!is.na(est_rob)),
              r = if (sum(complete.cases(est_main, est_rob)) > 2) cor(est_main, est_rob, use = "complete.obs") else NA_real_,
              same_direction = sum(sign(est_main) == sign(est_rob), na.rm = TRUE),
              hits_main = sum(q_main < 0.05, na.rm = TRUE), hits_robust = sum(q_rob < 0.05, na.rm = TRUE),
              hits_both = sum(q_main < 0.05 & q_rob < 0.05, na.rm = TRUE),
              main_only = sum(q_main < 0.05 & (is.na(q_rob) | q_rob >= 0.05), na.rm = TRUE),
              robust_only = sum(q_rob < 0.05 & (is.na(q_main) | q_main >= 0.05), na.rm = TRUE), .groups = "drop")
  s <- if (length(by)) tidyr::unite(mutate(s, across(all_of(by), as.character)), "subset", all_of(by), sep = " / ")
       else mutate(s, subset = "all")
  s <- dplyr::relocate(s, analysis, subset)
  robust_log <<- bind_rows(robust_log, s)
  print(s)
  invisible(s)
}

## ===== Analysis 0: data checks and preparation =====

## --- 0.1 Clinical data and codebook ---
meta <- read_excel(data_file, sheet = "meta") |>
  rename_with(str_trim) |>
  mutate(
    group = factor(group_levels[condition2 + 1], levels = group_levels),
    SCI   = factor(ifelse(condition == 1, "SCI", "non-SCI"), levels = c("non-SCI", "SCI")),
    across(c(level, completeness, Cause),
           ~ na_if(na_if(na_if(na_if(as.character(.x), "none"), "nonSCI"), "nd"), "normal")),
    level        = factor(level, levels = c("0", "1"), labels = c("below T6", "T6 and above")),
    completeness = factor(completeness, levels = c("0", "1"), labels = c("incomplete", "complete")),
    duration     = if_else(SCI == "SCI", as.numeric(duration), NA_real_),
    voiding      = factor(voiding, levels = 0:1, labels = c("spontaneous", "IC")),
    prophylaxis  = factor(prophylaxis, levels = 0:1, labels = c("no", "yes")),  # non-antibiotic
    SampleID     = na_if(SampleID, "no pellet"),
    across(c(Age, `urine crea`, CRP, `urine IgA1`, NLR), ~ suppressWarnings(as.numeric(.x))),  # some cells stored as text
    log2_crea    = log2(`urine crea`),  # urine creatinine, umol/L; log2 like every other logged host variable
    log2_CRP     = log2(CRP),
    log2_pIgG    = log2(as.numeric(pIgG)),   # plasma IgG: log2 like the other blood markers, so all read per doubling
    log2_IgA1    = log2(`urine IgA1`),   # already creatinine-normalized
    log2_NLR     = log2(NLR),
    # White-cell counts (10^9/L) are right-skewed: log2, so effects read per doubling.
    # Eosinophils include zeros: pseudocount = half the smallest non-zero count.
    # Basophils are not transformed: mostly zero, described only (see Basophils below).
    log2_Leucocytes  = log2(Leucocytes),
    log2_Neutrophil  = log2(Neutrophil),
    log2_Lymphocytes = log2(Lymphocytes),
    log2_Monocytes   = log2(Monocytes),
    log2_Eosinophil  = log2(Eosinophil + min(Eosinophil[Eosinophil > 0], na.rm = TRUE) / 2)
  )
# Voiding is adjusted for in every model: participants with unknown voiding are excluded
cat("Excluded for unknown voiding:", sum(is.na(meta$voiding)), "\n")
meta <- meta |> filter(!is.na(voiding))
stopifnot(!anyDuplicated(meta$UI), !anyDuplicated(na.omit(meta$SampleID)))
print(table(meta$group))
print(colSums(is.na(meta))[colSums(is.na(meta)) > 0])

## --- 0.2 Table 1 and group balance ---
# Decimals by size: 2 below 10, 1 from 10, none from 100 (e.g. 0.45, 12.3, 383)
sig3    <- function(v) sapply(v, function(x) formatC(x, format = "f", digits = if (abs(x) >= 100) 0 else if (abs(x) >= 10) 1 else 2))
med_iqr <- function(x) { x <- suppressWarnings(as.numeric(x)); x <- x[!is.na(x)]
  if (!length(x)) return(NA_character_)
  q <- quantile(x, c(0.25, 0.5, 0.75), names = FALSE)
  sprintf("%s (%s-%s)", sig3(q[2]), sig3(q[1]), sig3(q[3])) }
n_pct   <- function(x) { x <- suppressWarnings(as.numeric(x)); x <- x[!is.na(x)]
  sprintf("%d (%.0f%%)", sum(x == 1), 100 * mean(x == 1)) }
# Groups non-SCI, SCI (SCIa + SCIb), SCIa and SCIb, so every contrast has both of its columns
table1 <- bind_rows(mutate(meta, group = as.character(group)),
                    filter(meta, SCI == "SCI") |> mutate(group = "SCI")) |>
  mutate(group = factor(group, levels = c("non-SCI", "SCI", "SCIa", "SCIb"))) |>
  group_by(group) |>
  summarize(n = n(),
            age_median = median(Age), age_IQR = IQR(Age),
            traumatic = sum(Cause %in% "Traumatic"),   # cause of injury (SCI only)
            IC = sum(voiding == "IC"), prophylaxis = sum(prophylaxis == "yes"),
            other_meds = sum(other_meds == 1),
            level_T6_above = sum(level == "T6 and above", na.rm = TRUE),
            complete = sum(completeness == "complete", na.rm = TRUE),
            duration_median = median(duration, na.rm = TRUE),
            crea_median = median(`urine crea`),
            # Values per group as text for the table: n (%) of those with a result; median (Q1-Q3)
            CMV_seropositive_n_pct     = n_pct(CMV),
            CRP_median_IQR             = med_iqr(CRP),
            plasma_IgG_median_IQR      = med_iqr(pIgG),
            urine_IgA1_crea_median_IQR = med_iqr(`urine IgA1`),   # already per creatinine
            leukocytes_median_IQR      = med_iqr(Leucocytes),
            neutrophils_median_IQR     = med_iqr(Neutrophil),
            lymphocytes_median_IQR     = med_iqr(Lymphocytes),
            monocytes_median_IQR       = med_iqr(Monocytes),
            eosinophils_median_IQR     = med_iqr(Eosinophil),
            NLR_median_IQR             = med_iqr(NLR), .groups = "drop")
write.csv(table1, out_file("A0_table1.csv"), row.names = FALSE)
print(table1)

# Group differences for Table 1, as stated in the manuscript (descriptive, unadjusted):
# continuous variables Kruskal-Wallis across non-SCI, SCIa and SCIb (time since injury: SCIa and SCIb only);
# SCI-specific yes/no variables Fisher's exact test, SCIb vs SCIa; CMV Fisher's exact test across the three groups.
t1_dat <- meta |>
  transmute(group, SCI, Age, duration, urine_crea = `urine crea`, CRP, plasma_IgG = pIgG,
            urine_IgA1_crea = `urine IgA1`, leukocytes = Leucocytes, neutrophils = Neutrophil,
            lymphocytes = Lymphocytes, monocytes = Monocytes, eosinophils = Eosinophil, NLR,
            traumatic = as.integer(Cause %in% "Traumatic"),
            IC = as.integer(voiding == "IC"), prophylaxis = as.integer(prophylaxis == "yes"),
            other_meds = as.integer(other_meds == 1),
            level_T6_above = if_else(is.na(level), NA_integer_, as.integer(level == "T6 and above")),
            complete = if_else(is.na(completeness), NA_integer_, as.integer(completeness == "complete")),
            CMV_seropositive = suppressWarnings(as.integer(as.character(CMV))))
t1_cont    <- c("Age", "duration", "urine_crea", "CRP", "plasma_IgG", "urine_IgA1_crea", "leukocytes",
                "neutrophils", "lymphocytes", "monocytes", "eosinophils", "NLR")
t1_sci_bin <- c("traumatic", "IC", "prophylaxis", "other_meds", "level_T6_above", "complete")
fmt_p <- function(p) ifelse(is.na(p), "", fmt_pq(p))
table1_p <- bind_rows(
  map_dfr(t1_cont, function(v) {
    d <- t1_dat[!is.na(t1_dat[[v]]), ]; g <- droplevels(d$group)
    tibble(variable = v, test = "Kruskal-Wallis", groups = paste(levels(g), collapse = ", "),
           p.value = kruskal.test(d[[v]] ~ g)$p.value)
  }),
  map_dfr(t1_sci_bin, function(v) {
    d <- t1_dat[t1_dat$group %in% c("SCIa", "SCIb") & !is.na(t1_dat[[v]]), ]
    tibble(variable = v, test = "Fisher", groups = "SCIa, SCIb",
           p.value = fisher.test(table(droplevels(d$group), factor(d[[v]], levels = 0:1)))$p.value)
  }),
  local({
    d <- t1_dat[!is.na(t1_dat$CMV_seropositive), ]
    tibble(variable = "CMV_seropositive", test = "Fisher", groups = "non-SCI, SCIa, SCIb",
           p.value = fisher.test(table(d$group, factor(d$CMV_seropositive, levels = 0:1)))$p.value)
  })) |>
  mutate(p = fmt_p(p.value))
write.csv(table1_p, out_file("A0_table1_p.csv"), row.names = FALSE)
print(table1_p, n = Inf)

## --- 0.2b Table 1 as laid out in the manuscript ---
# One row per characteristic: non-SCI, SCIa, SCIb and p (tests as in table1_p above).
# t1_unknown: how SCI participants with unknown lesion level or completeness are handled in those two rows.
#   "as_no"   : counted as below T6 / not complete; % of all participants in the group (as the draft)
#   "exclude" : left out; % and Fisher's test on participants with a known value (n known shown)
t1_unknown      <- "as_no"
cat("Unknown lesion level (SCIa, SCIb):", sum(is.na(t1_dat$level_T6_above[t1_dat$group == "SCIa"])),
    sum(is.na(t1_dat$level_T6_above[t1_dat$group == "SCIb"])), "| unknown completeness:",
    sum(is.na(t1_dat$complete[t1_dat$group == "SCIa"])), sum(is.na(t1_dat$complete[t1_dat$group == "SCIb"])), "\n")
t1_ms_dat <- t1_dat
if (t1_unknown == "as_no") t1_ms_dat <- mutate(t1_ms_dat, across(c(level_T6_above, complete), ~ coalesce(.x, 0L)))
# p-values as printed in the table: <0.001; 3 decimals below 0.01; otherwise 2 significant digits, at least 2 decimals
p_ms <- function(p) ifelse(is.na(p), "", fmt_pq(p))   # <0.001, 0.004, 0.035, 0.43 (fmt_pq in the setup)
big  <- function(x) formatC(x, format = "f", digits = 0, big.mark = ",")
num  <- function(x) ifelse(abs(x) >= 1000, big(x), sig3(x))                       # thousands separator from 1,000
fg3  <- function(x) ifelse(abs(x) >= 1000, big(x), trimws(formatC(x, format = "fg", digits = 3)))   # 60.5, 54, 7.4
pct1 <- function(x) ifelse(x == 100, "100", sprintf("%.1f", x))
t1_cell <- function(x, g, type) {
  x <- suppressWarnings(as.numeric(x[t1_ms_dat$group == g])); x <- x[!is.na(x)]
  if (!length(x)) return("\u2013")
  q <- quantile(x, c(0.25, 0.5, 0.75), names = FALSE)
  switch(type,
    med_w  = sprintf("%s (%s)", fg3(q[2]), fg3(q[3] - q[1])),                  # median (IQR width)
    med    = fg3(q[2]),
    med_q  = sprintf("%s (%s\u2013%s)", num(q[2]), num(q[1]), num(q[3])),
    n_pct  = if (sum(x) == 0) "0" else sprintf("%d (%s)", as.integer(sum(x)), pct1(100 * mean(x))),
    n_pctk = if (sum(x) == 0) "0" else sprintf("%d/%d (%s)", as.integer(sum(x)), length(x), pct1(100 * mean(x))))
}
t1_rows <- tribble(
  ~label,                                   ~var,               ~type,   ~sci_only,
  "Age, years, median (IQR width)",          "Age",              "med_w", FALSE,
  "Traumatic injury, n (%)",                 "traumatic",        "n_pct", TRUE,
  "Lesion at or above T6, n (%)",           "level_T6_above",   "n_pct", TRUE,
  "Complete lesion, n (%)",                  "complete",         "n_pct", TRUE,
  "Time since injury, years, median",        "duration",         "med",   TRUE,
  "Intermittent catheterization, n (%)",     "IC",               "n_pct", FALSE,
  "Non-antibiotic UTI prophylaxis, n (%)",   "prophylaxis",      "n_pct", FALSE,
  "Other medication, n (%)",                 "other_meds",       "n_pct", FALSE,
  "Urine creatinine, \u00b5mol/L, median",        "urine_crea",       "med",   FALSE,
  "CMV seropositive, n (%)",                 "CMV_seropositive", "n_pct", FALSE,
  "CRP, mg/L, median (IQR)",                 "CRP",              "med_q", FALSE,
  "Plasma IgG, g/L, median (IQR)",           "plasma_IgG",       "med_q", FALSE,
  "Urine IgA1/creatinine, median (IQR)",     "urine_IgA1_crea",  "med_q", FALSE,
  "Leukocytes, \u00d710\u2079/L, median (IQR)",        "leukocytes",       "med_q", FALSE,
  "Neutrophils, \u00d710\u2079/L, median (IQR)",       "neutrophils",      "med_q", FALSE,
  "Lymphocytes, \u00d710\u2079/L, median (IQR)",       "lymphocytes",      "med_q", FALSE,
  "Monocytes, \u00d710\u2079/L, median (IQR)",         "monocytes",        "med_q", FALSE,
  "Eosinophils, \u00d710\u2079/L, median (IQR)",       "eosinophils",      "med_q", FALSE,
  "NLR, median (IQR)",                       "NLR",              "med_q", FALSE)
if (t1_unknown == "exclude") t1_rows$type[t1_rows$var %in% c("level_T6_above", "complete")] <- "n_pctk"
t1_p <- function(v) {
  if (!v %in% names(t1_ms_dat)) return(NA_real_)
  d <- t1_ms_dat[!is.na(t1_ms_dat[[v]]), ]
  if (v %in% t1_cont) return(kruskal.test(d[[v]] ~ droplevels(d$group))$p.value)
  if (v == "CMV_seropositive") return(fisher.test(table(d$group, factor(d[[v]], levels = 0:1)))$p.value)
  d <- d[d$group %in% c("SCIa", "SCIb"), ]                                   # SCI-specific yes/no: SCIb vs SCIa
  fisher.test(table(droplevels(d$group), factor(d[[v]], levels = 0:1)))$p.value
}
n_grp <- table(t1_ms_dat$group)
table1_ms <- t1_rows |>
  mutate(cells = pmap(list(var, type, sci_only), function(v, ty, s) sapply(group_levels, function(g)
           if (!v %in% names(t1_ms_dat)) "" else if (s && g == "non-SCI") "\u2013" else t1_cell(t1_ms_dat[[v]], g, ty))),
         p = p_ms(map_dbl(var, t1_p))) |>
  unnest_wider(cells) |>
  dplyr::select(Characteristic = label, all_of(group_levels), p)
names(table1_ms)[2:4] <- sprintf("%s (n = %d)", group_levels, as.integer(n_grp[group_levels]))
write.csv(table1_ms, out_file("Table1_manuscript.csv"), row.names = FALSE, fileEncoding = "UTF-8")
print(table1_ms, n = Inf, width = Inf)
print(table(meta$group, meta$voiding))
print(table(meta$group, meta$prophylaxis))

## --- 0.3a Classify below-LOD and missing values (urine and plasma sheets) ---
# Coding of the input files:
#   protein sheet (urine, plasma): a numeric concentration; a blank or NA cell has no value (whether it is
#   below LOD is read from the LOD sheet, not from the protein sheet)
#   LOD sheet (urine_LOD, plasma_LOD): TRUE (below LOD), FALSE (at or above LOD) or NA (no value from the
#   instrument); no blank cells are allowed
# Each cell then gets one status:
#   measured            : a value (TRUE or FALSE)          -> kept as reported (a value flagged TRUE counts as below LOD)
#   missing_below_LOD   : no value, flagged TRUE           -> half the protein's lowest measured value
#   missing_other       : flagged NA, or no value flagged FALSE -> the protein's median of measured values
#   unparsed            : text other than a number, blank or NA -> printed for checking, left NA
missing_codes <- c("NA", "N/A", "NAN", "NULL", "MISSING")

# Stop if an LOD matrix has blank cells: every cell must be TRUE, FALSE or NA
check_no_blanks <- function(d, file, id_col) {
  blank <- d |> pivot_longer(-all_of(id_col), names_to = "protein", values_to = "x") |>
    filter(is.na(x) | str_trim(x) == "")
  if (nrow(blank) > 0)
    stop(file, " has ", nrow(blank), " blank cell(s), e.g. ",
         paste(head(sprintf("%s %s / %s", id_col, blank[[id_col]], blank$protein), 5), collapse = "; "),
         ". Fill them with TRUE, FALSE or NA.", call. = FALSE)
}

classify_cells <- function(file, sheet = 1, lod_src, id_col = "UI") {
  lod_matrix_file <- paste0(lod_src$file, " [", lod_src$sheet, "]")   # label for messages
  prot <- read_excel(file, sheet = sheet, col_types = "text")
  if (!id_col %in% names(prot)) stop(file, ": no column named ", id_col, call. = FALSE)
  # read_excel reads a blank cell as NA and the text "NA" as "NA", so blanks in the matrix can be found
  lod_mat <- read_excel(lod_src$file, sheet = lod_src$sheet, col_types = "text")
  if (!id_col %in% names(lod_mat)) stop(lod_matrix_file, ": no column named ", id_col, call. = FALSE)
  check_no_blanks(lod_mat, lod_matrix_file, id_col)
  long <- prot |> pivot_longer(-all_of(id_col), names_to = "protein", values_to = "raw") |>
    mutate(across(all_of(id_col), ~ str_trim(as.character(.x))), protein = str_trim(protein),
           raw = str_trim(raw), value = suppressWarnings(as.numeric(raw)))
  lod_long <- lod_mat |> pivot_longer(-all_of(id_col), names_to = "protein", values_to = "lod_raw") |>
    mutate(across(all_of(id_col), ~ str_trim(as.character(.x))), protein = str_trim(protein),
           lod_raw = toupper(str_trim(lod_raw)),
           lod_flag = case_when(lod_raw %in% c("TRUE", "T")  ~ TRUE,
                                lod_raw %in% c("FALSE", "F") ~ FALSE,
                                TRUE                        ~ NA))
  bad_flag <- filter(lod_long, !lod_raw %in% c("TRUE", "T", "FALSE", "F", missing_codes))
  if (nrow(bad_flag) > 0) { cat(lod_matrix_file, ": cells other than TRUE, FALSE or NA (read as NA):\n"); print(bad_flag) }
  # Samples and proteins of the protein file that the LOD matrix does not cover
  no_s <- setdiff(unique(long[[id_col]]), lod_long[[id_col]]); no_p <- setdiff(unique(long$protein), lod_long$protein)
  if (length(no_s) || length(no_p))
    warning(lod_matrix_file, " does not cover samples ", paste(no_s, collapse = ", "), " / proteins ",
            paste(no_p, collapse = ", "), ": their cells without a value are treated as missing, not below LOD.",
            call. = FALSE)
  long <- long |>
    left_join(dplyr::select(lod_long, all_of(id_col), protein, lod_flag, lod_raw), by = c(id_col, "protein")) |>
    mutate(in_mat = !is.na(lod_raw),
           status = case_when(in_mat & is.na(lod_flag)            ~ "missing_other",   # NA in the matrix: no value
                              !is.na(value)                       ~ "measured",
                              lod_flag %in% TRUE                  ~ "missing_below_LOD",
                              is.na(raw) | raw == "" | toupper(raw) %in% missing_codes ~ "missing_other",
                              TRUE                                ~ "unparsed"),
           conflict = case_when(in_mat & !is.na(value) & is.na(lod_flag) ~ "value but LOD flag NA (set missing)",
                                is.na(value) & lod_flag %in% FALSE ~ "flag FALSE but no value (missing)",
                                TRUE ~ NA_character_),
           # below LOD: flagged TRUE, with or without a value; the exclusion rule counts below LOD and missing
           # together (excl_any)
           below_any = lod_flag %in% TRUE,
           excl_any  = below_any | status == "missing_other")
  cat(file, "+", lod_matrix_file, ": ", nrow(long), " cells; ", sum(long$below_any), " below LOD (",
      sum(long$below_any & !is.na(long$value)), " with a reported value, kept); ",
      sum(long$status == "missing_other"), " missing\n", sep = "")
  if (any(!is.na(long$conflict))) print(count(filter(long, !is.na(conflict)), conflict))
  long <- dplyr::select(long, -conflict, -in_mat, -lod_raw)
  list(long = long, id_col = id_col)
}

summarize_status <- function(cl) {
  tab <- function(by) {
    out <- cl$long |> count(.data[[by]], status) |>
      pivot_wider(names_from = status, values_from = n, values_fill = 0)
    for (s in c("measured", "missing_below_LOD", "missing_other", "unparsed")) if (!s %in% names(out)) out[[s]] <- 0L
    below <- cl$long |> group_by(.data[[by]]) |>
      summarize(share_below = mean(below_any), share_excl = mean(excl_any), .groups = "drop")
    out |> left_join(below, by = by) |>
      mutate(share_missing = missing_other / (measured + missing_below_LOD + missing_other + unparsed))
  }
  list(by_protein = tab("protein"), by_sample = tab(cl$id_col),
       unparsed = filter(cl$long, status == "unparsed"))
}

# Imputation rules; median_impute = FALSE leaves missing_other as NA (sensitivity analysis)
impute_cells <- function(cl, median_impute = TRUE) {
  long <- cl$long |> group_by(protein) |>
    mutate(half = suppressWarnings(min(value, na.rm = TRUE)) / 2,
           med  = median(value, na.rm = TRUE),
           final = case_when(status == "measured"                    ~ value,
                             status == "missing_below_LOD"           ~ half,
                             status == "missing_other" & median_impute ~ med,
                             TRUE                                    ~ NA_real_)) |>
    ungroup()
  no_lod <- long |> filter(status == "missing_below_LOD", is.na(half)) |> distinct(protein)
  if (nrow(no_lod) > 0) warning("No measured value for: ", paste(no_lod$protein, collapse = ", "),
                                " - their below-LOD cells stay NA")
  long |>
    dplyr::select(all_of(cl$id_col), protein, final) |>
    pivot_wider(names_from = protein, values_from = final) |>
    mutate(across(all_of(cl$id_col), ~ type.convert(.x, as.is = TRUE)))
}



# Sheet of data_file (stops with a message if it is missing)
protein_source <- function(sheet) {
  if (!sheet %in% excel_sheets(data_file)) stop("No '", sheet, "' sheet in ", data_file, ".", call. = FALSE)
  list(file = data_file, sheet = sheet)
}
u_src  <- protein_source("urine")
cat("Urine proteins read from", u_src$file, "\n")
u_cl   <- classify_cells(u_src$file, sheet = u_src$sheet,
                         lod_src = protein_source("urine_LOD"))
u_stat <- summarize_status(u_cl)
print(table(u_cl$long$status))
print(u_stat$unparsed)                          # fix these cells in the file before going on
write.csv(u_stat$by_protein, out_file("A0_urine_LOD_missing_by_protein.csv"), row.names = FALSE)
u_below   <- setNames(u_stat$by_protein$share_excl, u_stat$by_protein$protein)   # below LOD + missing
urine_raw    <- impute_cells(u_cl)                          # primary: half LOD + median
urine_raw_cc <- impute_cells(u_cl, median_impute = FALSE)   # sensitivity: no median imputation

# Samples where (almost) every protein is missing failed the assay: drop them
failed_u  <- u_stat$by_sample |> filter(share_missing > 0.5) |> pull(UI)
cat("Urine samples dropped as failed:", length(failed_u), "\n")
urine_raw    <- urine_raw    |> filter(!UI %in% type.convert(failed_u, as.is = TRUE))
urine_raw_cc <- urine_raw_cc |> filter(!UI %in% type.convert(failed_u, as.is = TRUE))

# Bacteriome sheets: missing or non-numeric cells (otherwise silently read as 0 in 0.5)
check_taxa <- function(sheet) {
  v <- as.matrix(read_excel(data_file, sheet = sheet, col_types = "text")[, -1])
  num <- matrix(suppressWarnings(as.numeric(v)), nrow(v))
  tibble(sheet = sheet, sample = colnames(v),
         missing = colSums(is.na(v) | str_trim(v) == ""),
         non_numeric = colSums(!is.na(v) & str_trim(v) != "" & is.na(num)))
}
taxa_check <- bind_rows(check_taxa("control"), check_taxa("sample"))
print(filter(taxa_check, missing > 0 | non_numeric > 0))

## --- 0.3 Urinary Olink proteins: LOD filter, dilution, log2 ---
# urine_raw comes from 0.3a (below LOD -> half the lowest measured value; other missing -> protein median)
prot_all  <- setdiff(names(urine_raw), "UI")
stopifnot(all(urine_raw$UI %in% meta$UI))
u_below   <- u_below[prot_all]                  # share below LOD or missing per protein, from 0.3a
u_miss    <- setNames(u_stat$by_protein$share_missing, u_stat$by_protein$protein)[prot_all]   # share "NA" only
# Primary: exclude proteins with >25% of samples below LOD or missing (counted together).
# Sensitivity: exclude only proteins with >25% "NA" cells (missing, not below LOD); proteins often below LOD
# stay in, their below-LOD cells at half the lowest measured value
prot_keep      <- names(u_below)[u_below <= lod_max_share]      # primary (25% below LOD or missing)
prot_keep_miss <- names(u_miss)[u_miss <= miss_max_share]       # sensitivity (25% missing only)
cat("Urine proteins kept: primary", length(prot_keep), "of", length(prot_all),
    "| sensitivity (25% missing only):", length(prot_keep_miss), "\n")
cat("Excluded in the primary analysis:", sort(setdiff(prot_all, prot_keep)), "\n")

## --- 0.3b Protein-set guard ---
# Every protein analysis must run on the same primary set. A stale object in the session, or a
# script run in parts after the LOD filter changed, can leave one analysis on an older and smaller
# set; the output files show this only as a lower row count, which is easy to miss. Each analysis
# that writes a protein-level table therefore reports the set it used, and the run stops on a mismatch.
check_prot_set <- function(ps, what) {
  miss <- setdiff(prot_keep, ps); extra <- setdiff(ps, prot_keep)
  cat(sprintf("%-38s %3d proteins", what, length(ps)))
  if (length(miss) || length(extra)) {
    cat(" | MISMATCH")
    if (length(miss))  cat(" | missing:", paste(miss,  collapse = ", "))
    if (length(extra)) cat(" | extra:",   paste(extra, collapse = ", "))
    cat("\n")
    stop(what, " ran on ", length(ps), " proteins, not the primary set of ", length(prot_keep),
         ". Re-run from section 0.3 so that every analysis uses the same proteins.", call. = FALSE)
  }
  cat(" | matches the primary set\n")
}

urine <- urine_raw
# missing values were already imputed in 0.3a
miss_keep <- colSums(is.na(urine[prot_keep]))
if (any(miss_keep > 0)) { cat("Kept proteins with missing values:\n"); print(miss_keep[miss_keep > 0]) }
urine <- urine |>
  mutate(across(all_of(prot_all), ~ log2(.x * dilution_factor))) |>
  inner_join(meta, by = "UI")

# Creatinine normalization (primary): log2(protein) - log2(creatinine).
# urine_nn keeps the non-normalized values for the sensitivity analysis.
urine_nn <- urine
urine    <- urine_nn |> mutate(across(all_of(prot_all), ~ .x - log2(`urine crea`)))
# Stop here if a kept protein still has missing values (usually: no LOD for its below-LOD cells)
check_complete <- function(d, prots, fluid) {
  bad <- colSums(!is.finite(as.matrix(d[prots])))
  if (any(bad > 0)) stop("Kept ", fluid, " proteins with missing values (cells): ",
    paste(sprintf("%s (%d)", names(bad)[bad > 0], bad[bad > 0]), collapse = ", "),
    ". Each needs at least one measured value.",
    call. = FALSE)
}
check_complete(urine, union(prot_keep, prot_keep_miss), "urine")   # covers every protein set used

## --- 0.5 Bacteriome: absolute abundance (cells/mL) ---
read_taxa <- function(sheet) {
  m <- read_excel(data_file, sheet = sheet) |> column_to_rownames("species") |> as.matrix()
  m[is.na(m)] <- 0
  m
}
ab_ctl <- read_taxa("control")
ab_sci <- read_taxa("sample")
taxa   <- union(rownames(ab_ctl), rownames(ab_sci))
pad    <- function(m) {
  out <- matrix(0, length(taxa), ncol(m), dimnames = list(taxa, colnames(m)))
  out[rownames(m), ] <- m
  out
}
ab <- t(cbind(pad(ab_ctl), pad(ab_sci)))   # samples x species
# Drop the pooled "Contaminants" row: contaminant reads are not part of the urinary bacteriome,
# so they are excluded from load, diversity, distances and differential abundance
contam <- grep("contaminant", colnames(ab), ignore.case = TRUE, value = TRUE)
cat("Removed from the bacteriome:", contam, "\n")
contam_cells <- if (length(contam)) rowSums(ab[, contam, drop = FALSE]) else setNames(numeric(nrow(ab)), rownames(ab))   # kept for the contaminant figure
ab <- ab[, setdiff(colnames(ab), contam), drop = FALSE]
species_info <- read_excel(data_file, sheet = "species")

mic <- meta |> filter(!is.na(SampleID))
stopifnot(setequal(mic$SampleID, rownames(ab)))
ab <- ab[mic$SampleID, ]
mic$load <- rowSums(ab)
mic$contam_load <- unname(contam_cells[mic$SampleID])   # contaminant cells/mL, not part of load
print(table(mic$group))
print(table(mic$group, load_positive = mic$load > 0))   # flow diagram: 67 (30 / 17 / 20)

prev <- colMeans(ab > 0)
ab_f <- ab[, prev >= prev_min, drop = FALSE]
cat("Species kept:", ncol(ab_f), "of", ncol(ab), "\n")

## --- 0.8 Plasma Olink proteins ---
# Optional check against a list of participants expected to have plasma data (plasma_expected_ui, setup block)
p_src  <- protein_source("plasma")
cat("Plasma proteins read from", p_src$file, "\n")
p_cl   <- classify_cells(p_src$file, sheet = p_src$sheet,
                         lod_src = protein_source("plasma_LOD"))   # same rules as 0.3a
p_ids  <- unique(type.convert(p_cl$long$UI, as.is = TRUE))
cat("Plasma UIs in file:", length(p_ids), "\n")
if (!is.null(plasma_expected_ui))
  cat("In file but not in plasma_expected_ui:", setdiff(p_ids, plasma_expected_ui),
      "| in plasma_expected_ui but not in file:", setdiff(plasma_expected_ui, p_ids), "\n")
cat("Plasma UIs without clinical data (dropped):", sort(setdiff(p_ids, meta$UI)), "\n")
cat("Participants without plasma:", sort(setdiff(meta$UI, p_ids)), "\n")
# Keep only participants in the clinical data who also have urine proteins (UIs common to urine and plasma), so
# below-LOD shares and imputation use the analyzed samples; extra UIs in the plasma and plasma_LOD sheets are left out
plasma_keep_ui <- intersect(meta$UI, urine_raw$UI)
cat("Plasma UIs left out (not in clinical data or without urine proteins):",
    sort(setdiff(unique(type.convert(p_cl$long$UI, as.is = TRUE)), plasma_keep_ui)), "\n")
p_cl$long <- filter(p_cl$long, type.convert(UI, as.is = TRUE) %in% plasma_keep_ui)
p_stat <- summarize_status(p_cl)
print(table(p_cl$long$status)); print(p_stat$unparsed)
write.csv(p_stat$by_protein, out_file("A0_plasma_LOD_missing_by_protein.csv"), row.names = FALSE)
plasma_raw      <- impute_cells(p_cl)
plasma_prot_all <- setdiff(names(plasma_raw), "UI")
p_below     <- setNames(p_stat$by_protein$share_excl, p_stat$by_protein$protein)[plasma_prot_all]
p_miss        <- setNames(p_stat$by_protein$share_missing, p_stat$by_protein$protein)[plasma_prot_all]
plasma_prot      <- names(p_below)[p_below <= lod_max_share]     # primary (25% below LOD or missing)
plasma_prot_miss <- names(p_miss)[p_miss <= miss_max_share]      # sensitivity (25% missing only)
plasma <- plasma_raw
# missing values were already imputed by impute_cells()
plasma <- plasma |>
  mutate(across(all_of(plasma_prot_all), log2)) |>
  inner_join(meta, by = "UI")
check_complete(plasma, union(plasma_prot, plasma_prot_miss), "plasma")
cat("Plasma samples:", nrow(plasma), " proteins kept: primary", length(plasma_prot), "of", length(plasma_prot_all),
    "| sensitivity (25% missing only):", length(plasma_prot_miss), "\n")
print(table(plasma$group))

## --- 0.9b Below LOD and missing per protein (Supplement 1, Tables S25 urine and S26 plasma) ---
# Per protein, n (%) of samples: below LOD (flagged TRUE in the LOD sheet, with or without a value),
# below LOD and missing (flagged TRUE, no value), and not below LOD but missing (flagged FALSE or NA, no value).
# Percentages are of the samples with that fluid; the last row totals all cells.
lod_counts <- function(cl, kept) {
  d <- cl$long |> mutate(no_value = is.na(value))
  tab <- d |> group_by(protein) |>
    summarize(n = n(),
              below_LOD         = sum(below_any),
              below_LOD_missing = sum(below_any & no_value),
              not_below_missing = sum(!below_any & no_value), .groups = "drop") |>
    mutate(kept = protein %in% kept) |> arrange(protein)
  tab <- bind_rows(tab, tab |> summarize(protein = "All proteins", across(c(n, below_LOD, below_LOD_missing, not_below_missing), sum),
                                         kept = NA))
  pct <- function(k) sprintf("%d (%.1f%%)", k, 100 * k / tab$n)
  tab |> mutate(`Below LOD, n (%)`                 = pct(below_LOD),
                `Below LOD and missing, n (%)`      = pct(below_LOD_missing),
                `Not below LOD and missing, n (%)`  = pct(not_below_missing),
                across(c(below_LOD, below_LOD_missing, not_below_missing), ~ 100 * .x / n, .names = "{.col}_pct"))
}
lod_counts_u <- lod_counts(u_cl, prot_keep)
lod_counts_p <- lod_counts(p_cl, plasma_prot)
write.csv(lod_counts_u, out_file("A0_urine_LOD_counts.csv"),  row.names = FALSE)   # Table S25
write.csv(lod_counts_p, out_file("A0_plasma_LOD_counts.csv"), row.names = FALSE)   # Table S26
print(tail(lod_counts_u, 1)); print(tail(lod_counts_p, 1))

## --- 0.10 Protein summary: median (IQR), below LOD and missing, per fluid, protein and group ---
# One row per fluid and protein, all analyzed participants and each group. Values as measured, before any
# imputation: urine in pg/mL after the assay dilution factor (not creatinine-normalized), plasma in pg/mL.
# Median (Q1-Q3) of the measured values only. Counts: below LOD = no value, flagged TRUE in the LOD matrix;
# measured < LOD = a value reported but flagged below LOD in the LOD matrix (counted as below LOD by the exclusion rule);
# missing = no value, not flagged below LOD. n = participants in the fluid's analysis set.
prot_summary_long <- function(cl, ids, fluid, factor = 1, kept) {
  d <- cl$long |>
    mutate(UI = type.convert(.data[[cl$id_col]], as.is = TRUE)) |>
    filter(UI %in% ids) |>
    left_join(dplyr::select(meta, UI, group), by = "UI") |>
    mutate(conc = value * factor)
  bind_rows(mutate(d, group = "All"), mutate(d, group = as.character(group))) |>
    mutate(group = factor(group, levels = c("All", group_levels))) |>
    group_by(protein, group) |>
    summarize(n = n(),
              n_measured = sum(status == "measured"),
              median = median(conc[status == "measured"]),
              Q1 = quantile(conc[status == "measured"], 0.25, names = FALSE, na.rm = TRUE),
              Q3 = quantile(conc[status == "measured"], 0.75, names = FALSE, na.rm = TRUE),
              n_below_LOD = sum(status == "missing_below_LOD"),
              n_measured_below_LOD = sum(status == "measured" & below_any),
              n_missing = sum(status == "missing_other"),
              n_unparsed = sum(status == "unparsed"), .groups = "drop") |>
    mutate(fluid = fluid, kept = protein %in% kept, .before = 1)
}
sig3_na <- function(v) vapply(v, function(x) if (is.na(x)) NA_character_ else sig3(x), character(1))   # NA-safe sig3
prot_summary <- bind_rows(
  prot_summary_long(u_cl, urine$UI,  "urine",  dilution_factor, prot_keep),
  prot_summary_long(p_cl, plasma$UI, "plasma", 1,               plasma_prot)) |>
  mutate(median_IQR = ifelse(n_measured == 0, "-", sprintf("%s (%s-%s)", sig3_na(median), sig3_na(Q1), sig3_na(Q3))))
# Wide, for the supplement: per group n, "median (Q1-Q3)", n below LOD (no value, flagged TRUE),
# n measured < LOD (value reported, flagged TRUE) and n missing, each counted separately
prot_summary_wide <- prot_summary |>
  dplyr::select(fluid, protein, kept, group, n, median_IQR, below_LOD = n_below_LOD,
                measured_below_LOD = n_measured_below_LOD, missing = n_missing) |>
  pivot_wider(names_from = group, values_from = c(n, median_IQR, below_LOD, measured_below_LOD, missing),
              names_glue = "{group}: {.value}", names_vary = "slowest") |>
  dplyr::select(fluid, protein, kept, starts_with("All"), starts_with("non-SCI"), starts_with("SCIa"),
                starts_with("SCIb")) |>
  arrange(fluid == "plasma", protein)
write.csv(prot_summary_wide, out_file("A0_protein_summary.csv"), row.names = FALSE)
print(head(prot_summary_wide, 5), width = Inf)

## ===== Analysis 1: bacteriome across non-SCI, SCIa and SCIb =====

## --- 1.1 Load and alpha diversity (all 73 pellets, no rarefaction) ---
# Families (main): observed families, Shannon and Simpson (Gini-Simpson, 1 - sum p^2) on family abundance.
# Species (supplement): observed species (richness), Shannon and Simpson on species abundance.
# Samples with zero load have no community: all are set to 0 for them.
fam_map <- setNames(species_info$Family, trimws(species_info$species))[colnames(ab)]
fam_map[is.na(fam_map)] <- "Unannotated"
mic <- mic |>
  mutate(log_load   = log10(load + 1),
         richness   = rowSums(ab > 0),                                   # observed species
         n_families = apply(ab > 0, 1, function(r) length(unique(fam_map[r]))),
         shannon    = ifelse(load > 0, vegan::diversity(ab, index = "shannon"), 0),
         simpson    = ifelse(load > 0, vegan::diversity(ab, index = "simpson"), 0))
fam_ab_alpha <- sapply(split(colnames(ab), fam_map), function(s) rowSums(ab[, s, drop = FALSE]))
mic <- mutate(mic,
              shannon_fam = ifelse(load > 0, vegan::diversity(fam_ab_alpha, index = "shannon"), 0),
              simpson_fam = ifelse(load > 0, vegan::diversity(fam_ab_alpha, index = "simpson"), 0))
# BH FDR within each contrast, separately for the main set (load and family alpha diversity) and the
# species alpha diversity (supplement)
alpha_test <- function(vars) map_dfr(vars, ~ run_contrasts(mic[[.x]], mic, "Age") |> mutate(outcome = .x)) |>
  group_by(contrast) |> mutate(q.value = p.adjust(p.value, "BH")) |> ungroup()
alpha_vars    <- c("log_load", "n_families", "shannon_fam", "simpson_fam")
alpha_vars_sp <- c("richness", "shannon", "simpson")
res_alpha    <- alpha_test(alpha_vars)
res_alpha_sp <- alpha_test(alpha_vars_sp)
write.csv(res_alpha,    out_file("A1_load_alpha.csv"), row.names = FALSE)          # main: load and families
write.csv(res_alpha_sp, out_file("A1_alpha_species.csv"), row.names = FALSE)       # supplement: species
print(res_alpha); print(res_alpha_sp)

## --- Family level: the main level of every bacteriome analysis ---
# Absolute abundance summed per family (species sheet). ab_fam (all families) is used for distances,
# ab_fam_f / log_fam (prevalence-filtered) for differential abundance and Analysis 4.
fam_of <- setNames(species_info$Family, trimws(species_info$species))[colnames(ab)]
fam_of[is.na(fam_of)] <- "Unannotated"
ab_fam   <- sapply(split(colnames(ab), fam_of), function(s) rowSums(ab[, s, drop = FALSE]))
ab_fam_f <- ab_fam[, colMeans(ab_fam > 0) >= prev_min, drop = FALSE]
log_fam  <- apply(ab_fam_f, 2, function(x) log10(x + min(x[x > 0]) / 2))
cat("Families kept:", ncol(ab_fam_f), "of", ncol(ab_fam), "\n")

## --- 1.2 Beta diversity on samples with load > 0 ---
pos <- mic$load > 0
mp  <- mic[pos, ]
# Primary: Bray-Curtis on log10(cells/mL + 1) at family level (main results); the same distances at species
# level are the supplementary analysis. Absolute loads span about 8 orders of magnitude, so on
# untransformed counts a few high-load samples dominate and most distances sit near 1.
beta_set <- function(A) {
  list(bc     = vegdist(log10(A[pos, ] + 1), method = "bray"),          # primary
       bc_raw = vegdist(A[pos, ], method = "bray"),                      # sensitivity: untransformed
       jac    = vegdist((A[pos, ] > 0) * 1, method = "jaccard"),         # presence/absence
       ait    = vegdist(A[pos, ], method = "robust.aitchison"))          # relative composition
}
beta_tests <- function(D) bind_rows(
  permanova_contrasts(D$bc,  mp, "Age") |> mutate(distance = "Bray-Curtis, log10 absolute"),
  # composition beyond load: same distance, with log10 load as an extra covariate
  permanova_contrasts(D$bc,  mp, c("Age", "log_load")) |> mutate(distance = "Bray-Curtis, log10 absolute, load-adjusted"),
  permanova_contrasts(D$bc_raw, mp, "Age") |> mutate(distance = "Bray-Curtis, untransformed absolute"),
  permanova_contrasts(D$jac, mp, "Age") |> mutate(distance = "Jaccard"),
  permanova_contrasts(D$ait, mp, "Age") |> mutate(distance = "robust Aitchison"))
D_fam <- beta_set(ab_fam); D_sp <- beta_set(ab)
bc    <- D_fam$bc                                 # main distance (families), used by 1c and Analysis 4
bc_sp <- D_sp$bc                                  # species level (supplement)
res_beta    <- beta_tests(D_fam) |> mutate(level = "family")
res_beta_sp <- beta_tests(D_sp)  |> mutate(level = "species")
write.csv(res_beta,    out_file("A1_permanova.csv"), row.names = FALSE)           # main: families
write.csv(res_beta_sp, out_file("A1_permanova_species.csv"), row.names = FALSE)   # supplement: species
print(res_beta); print(res_beta_sp)

pcoa_of <- function(D) { pc <- cmdscale(D, k = 2, eig = TRUE)
  list(pc = pc, eig_pct = round(100 * pc$eig[1:2] / sum(pc$eig[pc$eig > 0]), 1)) }   # % of positive eigenvalues
pc_fam <- pcoa_of(bc); pc_sp <- pcoa_of(bc_sp)
pcoa <- pc_fam$pc; eig_pct <- pc_fam$eig_pct      # main PCoA: families

## --- 1.3 Differential abundance (prevalence-filtered species) ---
log_ab <- apply(ab_f, 2, function(x) log10(x + min(x[x > 0]) / 2))

# Primary: Wilcoxon rank-sum per species and contrast, BH within contrast.
# Shift = Hodges-Lehmann estimate on log10 abundance (second group minus first), with 95% CI.
wilcox_contrasts <- function(x_log, x_abs, dat) map_dfr(names(contrast_sets), function(cn) {
  keep <- dat$group %in% contrast_sets[[cn]]
  g    <- droplevels(dat[[contrast_term[[cn]]]][keep])
  lv   <- levels(g)
  a <- g == lv[1]; b <- g == lv[2]
  # The Hodges-Lehmann CI cannot be computed when both groups are constant (e.g. all zero): p only
  wt <- tryCatch(suppressWarnings(wilcox.test(x_log[keep][b], x_log[keep][a], exact = FALSE, conf.int = TRUE)),
                 error = function(e) {
                   w <- suppressWarnings(wilcox.test(x_log[keep][b], x_log[keep][a], exact = FALSE))
                   w$estimate <- NA_real_; w$conf.int <- c(NA_real_, NA_real_); w
                 })
  tibble(contrast = ord_contrast(cn), group1 = lv[1], group2 = lv[2], n1 = sum(a), n2 = sum(b),
         median_cells1 = median(x_abs[keep][a]), median_cells2 = median(x_abs[keep][b]),
         prevalence1 = mean(x_abs[keep][a] > 0), prevalence2 = mean(x_abs[keep][b] > 0),
         shift_log10 = unname(wt$estimate), conf.low = wt$conf.int[1], conf.high = wt$conf.int[2],
         p.value = wt$p.value)
})
res_da <- map_dfr(colnames(ab_f), ~ wilcox_contrasts(log_ab[, .x], ab_f[, .x], mic) |>
                    mutate(species = .x)) |> add_fdr()
write.csv(res_da, out_file("A1_da_wilcoxon.csv"), row.names = FALSE)

# Family level (ab_fam, log_fam: set up before 1.2): same prevalence filter and test
res_da_fam <- map_dfr(colnames(ab_fam_f), ~ wilcox_contrasts(log_fam[, .x], ab_fam_f[, .x], mic) |>
                        mutate(family = .x)) |> add_fdr()
write.csv(res_da_fam, out_file("A1_da_wilcoxon_family.csv"), row.names = FALSE)

# Sensitivity: age- and voiding-adjusted linear model on log10 abundance
res_da_lm <- map_dfr(colnames(log_ab),
                     ~ run_contrasts(log_ab[, .x], mic, "Age") |> mutate(species = .x)) |> add_fdr()
res_da_fam_lm <- map_dfr(colnames(log_fam),
                         ~ run_contrasts(log_fam[, .x], mic, "Age") |> mutate(family = .x)) |> add_fdr()
write.csv(res_da_fam_lm, out_file("A1_da_lm_family.csv"), row.names = FALSE)

# Zero-inflated species: presence/absence, logistic
res_da_pa <- map_dfr(colnames(ab_f),
                     ~ run_contrasts(as.numeric(ab_f[, .x] > 0), mic, "Age", binomial()) |>
                       mutate(species = .x)) |> add_fdr()

# Sensitivity test: MaAsLin2 on relative abundance, one run per contrast (samples with load > 0)
cd <- as.data.frame(mic); rownames(cd) <- mic$SampleID
rel <- as.data.frame(ab_f[pos, ] / rowSums(ab[pos, ]))
maaslin_runs <- list(
  "SCI vs non-SCI"  = list(fx = c("SCI", "Age", "voiding"),   ref = "SCI,non-SCI",   keep = group_levels),
  "SCIa vs non-SCI" = list(fx = c("group", "Age", "voiding"), ref = "group,non-SCI", keep = c("non-SCI", "SCIa")),
  "SCIb vs SCIa"   = list(fx = c("group", "Age", "voiding"), ref = "group,SCIa",   keep = c("SCIa", "SCIb")))
res_maaslin <- map_dfr(names(maaslin_runs), function(cn) {
  r  <- maaslin_runs[[cn]]
  k  <- cd[pos, ]$group %in% r$keep
  md <- droplevels(cd[pos, ][k, ])
  mdir <- file.path(out_dir, "tables", "supplementary", "A1_maaslin2", gsub(" ", "_", cn))
  dir.create(mdir, recursive = TRUE, showWarnings = FALSE)   # MaAsLin2 does not create parent folders
  fit <- Maaslin2(input_data = rel[k, ], input_metadata = md,
                  output = mdir,
                  fixed_effects = r$fx, reference = r$ref,
                  normalization = "NONE", transform = "LOG", min_prevalence = 0,
                  plot_heatmap = FALSE, plot_scatter = FALSE)
  fit$results |> filter(metadata %in% c("SCI", "group")) |>
    mutate(conf.low = coef - qnorm(0.975) * stderr, conf.high = coef + qnorm(0.975) * stderr, .after = coef) |>
    mutate(contrast = ord_contrast(cn))
})

write.csv(res_da_lm, out_file("A1_da_lm_age.csv"),  row.names = FALSE)
write.csv(res_da_pa, out_file("A1_da_presence.csv"), row.names = FALSE)
write.csv(res_maaslin, out_file("A1_da_maaslin2.csv"), row.names = FALSE)

# Ten most abundant species overall (named in the composition bars; the rest are grouped as Other)
top <- names(sort(colSums(ab), decreasing = TRUE))[1:10]

## ===== Figures: Analysis 1 (run after the Analysis 1 code) =====
# Brackets with * for contrasts with q < 0.05 (age- and voiding-adjusted, BH within contrast; A1_load_alpha.csv,
# A1_alpha_species.csv); SCI vs non-SCI spans from non-SCI to the middle of SCIa and SCIb
bracket_pos <- tibble(contrast = c("SCI vs non-SCI", "SCIa vs non-SCI", "SCIb vs SCIa"),
                      x1 = c(1, 1, 2), x2 = c(2.5, 2, 3), tier = c(3, 1, 2))
# ranges: one row per outcome with the top of the data (top) and the bracket spacing (step), plus any facet column
sig_brackets <- function(res, ranges) {
  res |> filter(q.value < 0.05) |> mutate(contrast = as.character(contrast)) |>
    inner_join(bracket_pos, by = "contrast") |> inner_join(ranges, by = "outcome") |>
    group_by(outcome) |> mutate(y = top + step * rank(tier)) |> ungroup()
}
bracket_layers <- function(b) list(
  geom_segment(data = b, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.3),
  geom_segment(data = b, aes(x = x1, xend = x1, y = y, yend = y - 0.25 * step), inherit.aes = FALSE, linewidth = 0.3),
  geom_segment(data = b, aes(x = x2, xend = x2, y = y, yend = y - 0.25 * step), inherit.aes = FALSE, linewidth = 0.3),
  geom_text(data = b, aes(x = (x1 + x2) / 2, y = y + 0.05 * step, label = "*"), inherit.aes = FALSE, size = 4, vjust = 0.2))
sig_caption <- labs(caption = "* q < 0.05 (age, voiding; BH within contrast)\nBracket ending between SCIa and SCIb:\nSCI (SCIa + SCIb) vs non-SCI")
load_sig <- sig_brackets(res_alpha, tibble(outcome = "log_load", top = max(mic$log_load, na.rm = TRUE),
                                           step = 0.09 * diff(range(mic$log_load, na.rm = TRUE))))
f1a <- strip_plot(mic, group, log_load, "log10 load (cells/mL + 1)") + ggtitle("Bacterial load") +
  bracket_layers(load_sig) + sig_caption +
  theme(plot.caption = element_text(hjust = 0, size = 6.5))
# Alpha diversity: families in Fig_A1_bacteriome b (main), species in Fig_A1_species a (supplement);
# group labels at 90 degrees, * brackets per metric as for load
alpha_panel <- function(lab, title, res) {
  d <- mic |> dplyr::select(group, all_of(names(lab))) |>
    pivot_longer(-group, names_to = "metric") |>
    mutate(metric = factor(lab[metric], levels = lab))
  rng <- mic |> dplyr::select(all_of(names(lab))) |> pivot_longer(everything(), names_to = "outcome") |>
    group_by(outcome) |> summarize(top = max(value, na.rm = TRUE), step = 0.09 * diff(range(value, na.rm = TRUE)),
                                   .groups = "drop") |>
    mutate(metric = factor(lab[outcome], levels = lab))
  strip_plot(d, group, value, NULL, n_from = mic$group) + facet_wrap(~ metric, nrow = 1, scales = "free_y") +
    bracket_layers(sig_brackets(res, rng)) + sig_caption +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7), strip.text = element_text(size = 7),
          plot.caption = element_text(hjust = 0, size = 6.5)) + ggtitle(title)
}
f1b    <- alpha_panel(c(n_families = "Observed\nfamilies", shannon_fam = "Shannon\nindex", simpson_fam = "Gini\u2013Simpson\nindex"),
                      "Alpha diversity, families", res_alpha)
f1b_sp <- alpha_panel(c(richness = "Observed\nspecies", shannon = "Shannon\nindex", simpson = "Gini\u2013Simpson\nindex"),
                      "Alpha diversity, species", res_alpha_sp)
# PCoA panel with PERMANOVA R2 and p (marginal, adjusted for age and voiding) and PERMDISP p per contrast,
# primary distance; families in Fig_A1_bacteriome c (main), species in Fig_A1_species b (supplement)
pcoa_panel <- function(pco, res, title) {
  beta_lab <- res |> filter(distance == "Bray-Curtis, log10 absolute") |>
    mutate(lab = sprintf("%s: R\u00b2 = %.3f, %s\n   PERMDISP %s", sub("^[0-9] ", "", contrast), R2,
                         p_eq(p.value), p_eq(dispersion.p))) |>
    pull(lab) |> paste(collapse = "\n")
  ggplot(data.frame(PCo1 = pco$pc$points[, 1], PCo2 = pco$pc$points[, 2], group = mp$group),
         aes(PCo1, PCo2, color = group)) +
    geom_point(size = 1, alpha = 0.7) +
    stat_ellipse(level = 0.95, type = "t", linewidth = 0.4) +      # 95% ellipse per group
    scale_color_manual(values = grp_cols, labels = n_lab(mic$group), name = NULL) +   # n of the bacteriome set
    labs(x = sprintf("PCo1 (%.1f%%)", pco$eig_pct[1]), y = sprintf("PCo2 (%.1f%%)", pco$eig_pct[2])) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          plot.caption = element_text(hjust = 0, size = 6.5, lineheight = 1.1), legend.position = "bottom") +
    labs(caption = paste0("PERMANOVA (age, voiding) / PERMDISP\n", beta_lab, "\n",
                          paste(strwrap(zero_load_note(mic), 58), collapse = "\n"))) +   # wrapped to the panel width
    ggtitle(title)
}
f1c    <- pcoa_panel(pc_fam, res_beta,    "Bray-Curtis PCoA, families (log10)")
f1c_sp <- pcoa_panel(pc_sp,  res_beta_sp, "Bray-Curtis PCoA, species (log10)")
# Species-level differential abundance (every species passing the prevalence filter): Fig_A1_species c
# species-contrast pairs without a q-value (not tested in that contrast) are left out
f1d <- ggplot(filter(res_da, !is.na(q.value)), aes(shift_log10, reorder(species, shift_log10, FUN = function(z) mean(z, na.rm = TRUE)))) +
  geom_vline(xintercept = 0) +
  geom_linerange(aes(xmin = conf.low, xmax = conf.high), color = "gray50") +
  geom_point(aes(fill = q.value < 0.05), shape = 21, size = 2) +
  scale_fill_manual(values = c(`FALSE` = "white", `TRUE` = "black"), labels = sig_labs, name = "q < 0.05") +
  facet_wrap(~ contrast, nrow = 1, labeller = labeller(contrast = contrast_lab(mic$group))) +
  labs(x = "Shift, log10 abundance (Hodges-Lehmann, 95% CI)", y = NULL,
       title = "Differential abundance by species") +
  theme(legend.position = "bottom", axis.text.y = element_text(face = "italic"))
# Species composition (Fig_A1_species d): every sample, grouped by analysis group. ab has no contaminant column (dropped in 0.5), so neither the bars
# nor "Other" contain contaminants. Bar height = log10 load; the colors split each bar
# by the species' share of that sample's load (top 10 species overall, the rest as Other)
samp <- as.data.frame(ab) |> rownames_to_column("SampleID") |>
  pivot_longer(-SampleID, names_to = "species", values_to = "cells") |>
  mutate(species = if_else(species %in% top, species, "Other")) |>
  group_by(SampleID, species) |> summarize(cells = sum(cells), .groups = "drop") |>
  group_by(SampleID) |>
  mutate(total = sum(cells), share = if_else(total > 0, cells / total, 0)) |> ungroup() |>
  left_join(dplyr::select(mic, SampleID, group), by = "SampleID") |>
  mutate(height = share * log10(total + 1), SampleID = reorder(SampleID, total))
f1e <- ggplot(samp, aes(SampleID, height, fill = species)) + geom_col(width = 0.9) +
  facet_grid(~ group, scales = "free_x", space = "free_x", labeller = labeller(group = n_lab(mic$group))) +
  scale_fill_manual(values = species_cols(samp$species), name = NULL) +
  labs(x = "Samples, ordered by load within group", y = "log10 load (cells/mL + 1)",
       title = "Composition per sample, species") +
  guides(fill = guide_legend(ncol = 3)) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = "bottom", legend.text = element_text(face = "italic", size = 7))
# Family composition (Fig_A1_bacteriome e): the same per-sample bars at family level (top 10 families overall, the rest as Other)
fam_cells <- sapply(split(colnames(ab), fam_map), function(s) rowSums(ab[, s, drop = FALSE]))
top_fam   <- names(sort(colSums(fam_cells), decreasing = TRUE))[1:10]
samp_fam <- as.data.frame(fam_cells) |> rownames_to_column("SampleID") |>
  pivot_longer(-SampleID, names_to = "family", values_to = "cells") |>
  mutate(family = if_else(family %in% top_fam, family, "Other")) |>
  group_by(SampleID, family) |> summarize(cells = sum(cells), .groups = "drop") |>
  group_by(SampleID) |>
  mutate(total = sum(cells), share = if_else(total > 0, cells / total, 0)) |> ungroup() |>
  left_join(dplyr::select(mic, SampleID, group), by = "SampleID") |>
  mutate(height = share * log10(total + 1),
         SampleID = factor(SampleID, levels = levels(samp$SampleID)))   # same sample order as the species bars
f1e_fam <- ggplot(samp_fam, aes(SampleID, height, fill = family)) + geom_col(width = 0.9) +
  facet_grid(~ group, scales = "free_x", space = "free_x", labeller = labeller(group = n_lab(mic$group))) +
  scale_fill_manual(values = species_cols(samp_fam$family), name = NULL) +
  labs(x = "Samples, ordered by load within group", y = "log10 load (cells/mL + 1)",
       title = "Composition per sample, bacterial families") +
  guides(fill = guide_legend(ncol = 3)) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = "bottom", legend.text = element_text(face = "italic", size = 7))
# Family-level differential abundance (Fig_A1_bacteriome d): every family passing the prevalence filter
f1f <- ggplot(res_da_fam, aes(shift_log10, reorder(family, shift_log10, FUN = function(z) mean(z, na.rm = TRUE)))) +
  geom_vline(xintercept = 0) +
  geom_linerange(aes(xmin = conf.low, xmax = conf.high), color = "gray50") +
  geom_point(aes(fill = q.value < 0.05), shape = 21, size = 2) +
  scale_fill_manual(values = c(`FALSE` = "white", `TRUE` = "black"), labels = sig_labs, name = "q < 0.05") +
  facet_wrap(~ contrast, nrow = 1, labeller = labeller(contrast = contrast_lab(mic$group))) +
  labs(x = "Shift, log10 abundance (Hodges-Lehmann, 95% CI)", y = NULL,
       title = "Differential abundance by family") +
  theme(legend.position = "bottom", axis.text.y = element_text(face = "italic"))
h_fam <- 1.6 + 0.2 * n_distinct(res_da_fam$family)   # panel height grows with the number of families
h_sp  <- 1.6 + 0.2 * n_distinct(res_da$species)

# Fig_A1_bacteriome (families, the main level): a load | c PCoA, b alpha diversity, d family differential
# abundance, e family composition per sample
fig1 <- f1a + f1b + f1c + f1f + f1e_fam +
  plot_layout(design = "AACC\nBBBB\nDDDD\nEEEE", heights = c(3.4, 3.2, h_fam, 3.6)) +   # row heights in inches
  plot_annotation(tag_levels = "a")
ggsave(out_file("Fig_A1_bacteriome.png"), fig1, width = 7.2, height = 3.4 + 3.2 + h_fam + 3.6, dpi = 400)
save_panels("Fig_A1_bacteriome.png", list(a = f1a, b = f1b, c = f1c, d = f1f, e = f1e_fam),
            sizes = list(b = c(7.2, 3.4), c = c(4.4, 4.4), d = c(7.2, h_fam), e = c(7.2, 3.4)))

# Fig_A1_species (Supplement 2, Figure S2): a species alpha diversity, b species PCoA with PERMANOVA,
# c species differential abundance, d species composition per sample (same sample order as Fig_A1_bacteriome e)
fig1sp <- f1b_sp + f1c_sp + f1d + f1e +
  plot_layout(design = "AABB\nCCCC\nDDDD", heights = c(3.4, h_sp, 3.4)) + plot_annotation(tag_levels = "a")
ggsave(out_file("Fig_A1_species.png"), fig1sp, width = 7.2, height = 3.4 + h_sp + 3.6, dpi = 400)
save_panels("Fig_A1_species.png", list(a = f1b_sp, b = f1c_sp, c = f1d, d = f1e),
            sizes = list(a = c(3.6, 3.4), b = c(3.6, 3.4), c = c(7.2, h_sp), d = c(7.2, 3.4)))

# Sensitivity: Wilcoxon shift vs age- and voiding-adjusted model
# Compared on the evidence scale (-log10 p): with many zeros the Hodges-Lehmann shift is ~0 for most species,
# so effect sizes are not comparable between the two tests; agreement of the q < 0.05 calls is what matters
# Families (main level, as requested) and species, each test FDR-corrected within its level
sens_join <- function(w, l, key) w |> dplyr::select(taxon = all_of(key), contrast, p_w = p.value, q_w = q.value) |>
  inner_join(l |> dplyr::select(taxon = all_of(key), contrast, est_lm = estimate, p_lm = p.value, q_lm = q.value),
             by = c("taxon", "contrast"))
sens1 <- bind_rows(sens_join(res_da_fam, res_da_fam_lm, "family") |> mutate(level = "Bacterial families"),
                   sens_join(res_da, res_da_lm, "species") |> mutate(level = "Species")) |>
  mutate(level = factor(level, levels = c("Bacterial families", "Species")),
         call = factor(case_when(q_w < 0.05 & q_lm < 0.05 ~ "both",
                                 q_w < 0.05                ~ "Wilcoxon only",
                                 q_lm < 0.05               ~ "adjusted model only",
                                 TRUE                      ~ "neither"),
                       levels = c("both", "Wilcoxon only", "adjusted model only", "neither")))
print(count(sens1, level, contrast, call))
f1s <- ggplot(sens1, aes(-log10(p_w), -log10(p_lm), color = call)) +
  geom_abline(linetype = 2, color = "gray60") + geom_point(size = 1.2) +
  geom_text(data = filter(sens1, call != "neither"), aes(label = taxon), size = 2, hjust = 1.08, fontface = "italic",
            check_overlap = TRUE, show.legend = FALSE) +
  facet_grid(level ~ contrast, labeller = labeller(contrast = contrast_lab(mic$group))) +
  scale_color_manual(values = c(both = "black", "Wilcoxon only" = "#B2182B",
                                 "adjusted model only" = "#2166AC", neither = "gray75"),
                      name = "q < 0.05", drop = FALSE) +
  labs(x = "-log10 p, Wilcoxon (primary)", y = "-log10 p, age- and voiding-adjusted model",
       title = "Sensitivity: Wilcoxon vs age- and voiding-adjusted model, per family and species") +
  theme(legend.position = "bottom")
ggsave(out_file("Fig_A1_sensitivity.png"), f1s, width = 7.2, height = 6, dpi = 400)

# Contaminants per sample (removed before every bacteriome analysis): a, contaminant share of each sample's
# total (contaminant + bacterial cells/mL), samples in the same order as the composition bars (Fig_A1_bacteriome e);
# b, contaminant load per group. Samples with bacterial load 0 after removal are marked (open circle).
cont <- mic |> dplyr::select(SampleID, group, load, contam_load) |>
  mutate(total = load + contam_load, share = if_else(total > 0, contam_load / total, NA_real_),
         zero_after = load == 0, log_contam = log10(contam_load + 1),
         SampleID = factor(SampleID, levels = levels(samp$SampleID)))
print(cont |> group_by(group) |> summarize(n = n(), with_contaminants = sum(contam_load > 0),
                                           median_share = median(share, na.rm = TRUE),
                                           zero_after_removal = sum(zero_after)))
f1k_a <- ggplot(cont, aes(SampleID, share, fill = group)) + geom_col(width = 0.9) +
  geom_point(data = filter(cont, zero_after), aes(y = 1.06), shape = 21, fill = "white", size = 1.2) +
  facet_grid(~ group, scales = "free_x", space = "free_x", labeller = labeller(group = n_lab(mic$group))) +
  scale_fill_manual(values = grp_cols, guide = "none") +
  scale_y_continuous(labels = scales::percent, breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  labs(x = "Samples, ordered by bacterial load within group (as in Fig_A1_bacteriome e)",
       y = "Contaminant share of total cells", title = "Contaminant share per sample (open circle = no bacteria left)") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
f1k_b <- strip_plot(cont, group, log_contam, "Contaminant load\n(log10 cells/mL + 1)") +
  ggtitle("Contaminant load per group")
fig1k <- f1k_a / f1k_b + plot_layout(heights = c(1.2, 1)) + plot_annotation(tag_levels = "a")
ggsave(out_file("Fig_A1_contaminants.png"), fig1k, width = 7.2, height = 5.6, dpi = 400)

## ===== Analysis 2: urinary proteins across non-SCI, SCIa and SCIb =====

## --- 2.1 Per-protein models: log2(protein/creatinine) ~ contrast + Age ---
# Estimates are log2 fold changes of creatinine-normalized protein
res_prot <- map_dfr(prot_keep, ~ run_contrasts(urine[[.x]], urine, "Age") |>
                      mutate(protein = .x)) |> add_fdr()
write.csv(res_prot, out_file("A2_urine_proteins.csv"), row.names = FALSE)

# Sensitivity: non-normalized values with log2 urine creatinine as a covariate instead of the ratio
# (crea.* columns: the creatinine term, log2 protein per doubling of creatinine; 1 = the ratio's assumption)
res_prot_nn <- map_dfr(prot_keep, ~ run_contrasts(urine_nn[[.x]], urine_nn, c("Age", "log2_crea")) |>
                         mutate(protein = .x)) |> add_fdr() |> mutate(adjusted_for = "age, voiding, log2 creatinine")
write.csv(res_prot_nn, out_file("A2_urine_proteins_nonnormalized.csv"), row.names = FALSE)
check_prot_set(unique(res_prot_nn$protein), "A2 non-normalized proteins")

# Sensitivity: no median imputation (missing values not flagged below LOD left out)
urine_cc <- urine_raw_cc |>
  mutate(across(all_of(prot_all), ~ log2(.x * dilution_factor))) |>
  inner_join(meta, by = "UI") |>
  mutate(across(all_of(prot_all), ~ .x - log2(`urine crea`)))
res_prot_cc <- map_dfr(prot_keep, ~ run_contrasts(urine_cc[[.x]], urine_cc, "Age") |>
                         mutate(protein = .x)) |> add_fdr()
write.csv(res_prot_cc, out_file("A2_urine_proteins_no_median_imputation.csv"), row.names = FALSE)

# Sensitivity: robust regression (MM-estimation, rob_contrasts() in the setup), BH within contrast
res_prot_rob <- map_dfr(prot_keep, ~ rob_contrasts(urine[[.x]], urine, "Age") |> mutate(protein = .x)) |> add_fdr()
write.csv(res_prot_rob, out_file("A2_urine_proteins_robust.csv"), row.names = FALSE)
rob_compare(res_prot, res_prot_rob, "A2 urine proteins", "protein", "contrast")

# Sensitivity: restrict to participants with bacteriome data
urine_sub <- urine |> filter(UI %in% mic$UI)
res_prot_sub <- map_dfr(prot_keep, ~ run_contrasts(urine_sub[[.x]], urine_sub, "Age") |>
                          mutate(protein = .x)) |> add_fdr()
write.csv(res_prot_sub, out_file("A2_urine_proteins_bacteriome_subset.csv"), row.names = FALSE)

## --- 2.2 Global profile: PERMANOVA on scaled log2(protein/creatinine) ---
cc_u <- complete.cases(urine[prot_keep])    # distance-based tests need complete rows
d_u  <- dist(scale(urine[cc_u, prot_keep]))
res_prot_global <- permanova_contrasts(d_u, urine[cc_u, ], "Age")
write.csv(res_prot_global, out_file("A2_urine_permanova.csv"), row.names = FALSE)
print(res_prot_global)

## --- 2.2b Sensitivity: missing-only protein exclusion ---
# Only proteins with >25% "NA" cells are excluded; proteins often below LOD stay in (below-LOD cells at half
# the lowest measured value). Same models and PERMANOVA as the primary analysis, compared with the primary rule.
sens_sets <- list(missing_only = prot_keep_miss)
res_prot_sens <- lapply(sens_sets, function(ps)
  map_dfr(ps, ~ run_contrasts(urine[[.x]], urine, "Age") |> mutate(protein = .x)) |> add_fdr())
excl_rule_cmp <- map_dfr(names(sens_sets), function(nm)
  full_join(res_prot |> dplyr::select(protein, contrast, q_primary = q.value),
            res_prot_sens[[nm]] |> dplyr::select(protein, contrast, q_rule = q.value),
            by = c("protein", "contrast")) |>
    group_by(contrast) |>
    summarize(rule = nm, proteins_primary = sum(!is.na(q_primary)), proteins_rule = sum(!is.na(q_rule)),
              hits_primary = sum(q_primary < 0.05, na.rm = TRUE), hits_rule = sum(q_rule < 0.05, na.rm = TRUE),
              # hits only the sensitivity rule can give: proteins the primary rule excludes
              rule_hits_on_excluded = sum(q_rule < 0.05 & is.na(q_primary), na.rm = TRUE),
              # primary hits that lose q < 0.05 when more proteins share the FDR correction
              primary_hits_lost = sum(q_primary < 0.05 & q_rule >= 0.05, na.rm = TRUE),
              .groups = "drop"))
write.csv(excl_rule_cmp, out_file("A2_exclusion_rule_comparison.csv"), row.names = FALSE)
print(excl_rule_cmp)

## --- 2.3 Figures ---
# Report and highlight proteins with q < 0.05 and log2 FC >= 2 or <= -2 (at least 4-fold up or down)
lfc    <- 2                        # log2 fold-change cut-off for reporting, highlighting and labels
fc_cut <- round(2^lfc, 1)          # the same cut-off as a fold change (4)
lab_up <- sprintf("q < 0.05, log2 FC \u2265 %s", lfc)
lab_dn <- sprintf("q < 0.05, log2 FC \u2264 -%s", lfc)
lab_lo <- sprintf("q < 0.05, |log2 FC| < %s", lfc)
vdat <- res_prot |>
  mutate(fc_class = factor(case_when(
    q.value < 0.05 & estimate >=  lfc ~ lab_up,
    q.value < 0.05 & estimate <= -lfc ~ lab_dn,
    q.value < 0.05                    ~ lab_lo,
    TRUE                              ~ "q \u2265 0.05"),
    levels = c(lab_up, lab_dn, lab_lo, "q \u2265 0.05")))
fc_cols <- setNames(c("#B2182B", "#2166AC", "black", "gray75"), levels(vdat$fc_class))
print(count(vdat, contrast, fc_class))
# Labels: every highlighted protein, placed by ggrepel so that no two labels overlap;
# where a panel is too crowded, ggrepel drops the labels it cannot place (count printed below)
lab_dat <- filter(vdat, q.value < 0.05, abs(estimate) >= lfc)
cat("Proteins highlighted per contrast:\n"); print(count(lab_dat, contrast))
p_volc <- ggplot(vdat, aes(estimate, -log10(p.value), color = fc_class)) +
  geom_vline(xintercept = c(-lfc, lfc), linetype = "dashed", linewidth = 0.3, color = "gray50") +
  geom_point(size = 1) +
  ggrepel::geom_text_repel(data = lab_dat, aes(label = protein), size = 2, max.overlaps = 15,
                           segment.size = 0.2, segment.color = "gray60", min.segment.length = 0,
                           box.padding = 0.15, point.padding = 0.1, seed = 2026, show.legend = FALSE) +
  facet_wrap(~ contrast, labeller = labeller(contrast = contrast_lab(urine$group))) +
  scale_color_manual(values = fc_cols, name = NULL, drop = FALSE) +
  labs(x = sprintf("log2 fold change (creatinine-normalized); dashed lines = \u00b1%s (%s-fold)", lfc, fc_cut), y = "-log10 p") +
  theme(legend.position = "bottom")

## ===== Figures: Analysis 2 (run after the Analysis 2 code) =====
f2a <- p_volc + ggtitle("Urinary proteins (creatinine-normalized)")
sig2 <- unique(res_prot$protein[res_prot$q.value < 0.05])
# Rows ordered by the SCI vs non-SCI effect; * = q < 0.05 in that contrast (centered in the tile)
hm2 <- filter(res_prot, protein %in% sig2) |>
  mutate(protein = reorder(protein, if_else(contrast == "SCI vs non-SCI", estimate, NA_real_),
                           FUN = function(z) mean(z, na.rm = TRUE)),
         star = if_else(q.value < 0.05, "*", NA_character_))
f2b <- ggplot(hm2, aes(contrast, protein, fill = estimate)) +
  geom_tile() + geom_text(aes(label = star), size = 2.2, vjust = 0.75, na.rm = TRUE) +
  scale_fill_div("log2 FC") + scale_x_discrete(labels = contrast_lab(urine$group)) +
  labs(x = NULL, y = NULL, title = "Significant proteins (* q < 0.05)") +
  theme(axis.text.y = element_text(size = 5), axis.text.x = element_text(angle = 45, hjust = 1))
# Fig_A2_urine_proteins (a volcano, b significant proteins; c, d protein modules from Analysis 2b) is put
# together and saved in the Analysis 2b figure block, after the modules exist

# Sensitivity: each sensitivity analysis against the main model
sens2 <- bind_rows(res_prot_nn  |> mutate(analysis = "Non-normalized + log2 creatinine"),
                   res_prot_rob |> mutate(analysis = "Robust regression"),
                   res_prot_sub |> mutate(analysis = "Bacteriome subset"),
                   res_prot_cc  |> mutate(analysis = "No median imputation")) |>
  dplyr::select(protein, contrast, analysis, estimate) |>
  inner_join(dplyr::select(res_prot, protein, contrast, main = estimate), by = c("protein", "contrast"))
# Agreement per panel: Pearson r between main and sensitivity log2 FC (with 95% CI and n), saved as a table
agree2 <- sens2 |> group_by(analysis, contrast) |>
  summarize(n = n(), r = cor(main, estimate), r_low = cor.test(main, estimate)$conf.int[1],
            r_high = cor.test(main, estimate)$conf.int[2], .groups = "drop")
write.csv(agree2, out_file("A2_sensitivity_agreement.csv"), row.names = FALSE)
print(agree2)
f2s <- ggplot(sens2, aes(main, estimate)) + geom_abline(linetype = 2) +
  geom_point(size = 0.6, color = "gray30") + facet_grid(analysis ~ contrast, labeller = labeller(contrast = contrast_lab(urine$group), analysis = label_wrap_gen(16))) +
  geom_text(data = agree2, aes(x = -Inf, y = Inf, label = sprintf("r = %.2f", r)),
            hjust = -0.15, vjust = 1.4, size = 2.6, inherit.aes = FALSE) +
  labs(x = "log2 FC, main model", y = "log2 FC, sensitivity analysis", title = "Sensitivity analyses")
ggsave(out_file("Fig_A2_sensitivity.png"), f2s, width = 7.2, height = 6, dpi = 400)

## ===== Analysis 2b: co-regulated protein modules (part of Analysis 2) =====
# Needs: urine, prot_keep; helpers run_contrasts(), add_fdr()
Xp <- scale(as.matrix(urine[prot_keep]))
e4_modules <- function(X, h = 0.5, min_size = 3) {
  hc <- hclust(as.dist(1 - abs(cor(X, method = "spearman"))), method = "average")
  cl <- cutree(hc, h = h)
  small <- as.integer(names(which(table(cl) < min_size)))
  cl[cl %in% small] <- 0                    # 0 = unassigned
  list(hc = hc, cl = cl)
}
mods    <- e4_modules(Xp)
mod_ids <- setdiff(sort(unique(mods$cl)), 0)
mods$cl[mods$cl > 0] <- match(mods$cl[mods$cl > 0], mod_ids)   # renumber modules 1..k
mod_ids <- seq_along(mod_ids)
cat("Modules:", length(mod_ids), " unassigned proteins:", sum(mods$cl == 0), "\n")

## --- 2b.1 Module scores (PC1, signed to the module mean) ---
mod_scores <- sapply(mod_ids, function(m) {
  Xm <- Xp[, mods$cl == m, drop = FALSE]
  pc <- prcomp(Xm)$x[, 1]
  if (cor(pc, rowMeans(Xm)) < 0) -pc else pc
})
colnames(mod_scores) <- paste0("M", mod_ids)
mod_scores <- scale(mod_scores)            # differences in SD units

## --- 2b.2 Stability: bootstrap co-clustering ---
set.seed(2026)
co <- matrix(0, ncol(Xp), ncol(Xp))
for (b in 1:200) {
  cb <- e4_modules(Xp[sample(nrow(Xp), replace = TRUE), ])$cl
  co <- co + (outer(cb, cb, "==") & outer(cb > 0, cb > 0, "&"))
}
co <- co / 200
stab <- sapply(mod_ids, function(m) { k <- mods$cl == m; s <- co[k, k]; mean(s[upper.tri(s)]) })
membership <- tibble(protein = prot_keep, module = ifelse(mods$cl == 0, "unassigned", paste0("M", mods$cl))) |>
  left_join(tibble(module = paste0("M", mod_ids), stability = stab), by = "module")

## --- 2b.3 Three contrasts on module scores ---
res_e4 <- map_dfr(colnames(mod_scores), ~ run_contrasts(mod_scores[, .x], urine, "Age") |>
                    mutate(module = .x)) |> add_fdr() |>
  left_join(distinct(membership, module, stability), by = "module")

write.csv(membership, out_file("A2b_module_membership.csv"), row.names = FALSE)
write.csv(res_e4,     out_file("A2b_module_contrasts.csv"),  row.names = FALSE)

## ===== Figures: Analysis 2b, and the full Fig_A2_urine_proteins (run after the Analysis 2b code) =====
ord <- prot_keep[mods$hc$order]
hm_e4 <- as_tibble(cor(Xp, method = "spearman"), rownames = "p1") |>
  pivot_longer(-p1, names_to = "p2", values_to = "rho") |>
  mutate(p1 = factor(p1, levels = ord), p2 = factor(p2, levels = rev(ord)))
# Module boxes: each module's proteins are contiguous in the clustering order; box and label per module
n_ord <- length(ord)
mod_box <- tibble(protein = ord, pos = seq_along(ord), cl = mods$cl[mods$hc$order]) |>
  filter(cl > 0) |> group_by(cl) |> summarize(lo = min(pos), hi = max(pos), .groups = "drop") |>
  mutate(module = paste0("M", cl))
f2c <- ggplot(hm_e4, aes(p1, p2, fill = rho)) + geom_tile() + scale_fill_div("Spearman \u03c1") +
  annotate("rect", xmin = mod_box$lo - 0.5, xmax = mod_box$hi + 0.5,
           ymin = n_ord - mod_box$hi + 0.5, ymax = n_ord - mod_box$lo + 1.5,
           fill = NA, color = "black", linewidth = 0.4) +
  annotate("text", x = mod_box$hi + 0.7, y = n_ord - mod_box$lo + 1.2, label = mod_box$module,
           hjust = 0, vjust = 1, size = 2.6, fontface = "bold") +
  labs(x = NULL, y = NULL) + coord_fixed(clip = "off") +
  # protein names on both axes, in the clustering order (x top to bottom = y left to right)
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 4.5),
        axis.text.y = element_text(size = 4.5), axis.ticks = element_line(linewidth = 0.2)) +
  ggtitle("Protein modules (clustered correlations)")
f2d <- res_e4 |>
  mutate(label = sprintf("%s (stability %.2f)", module, stability),
         contrast = factor(contrast, levels = names(contrast_sets))) |>
  ggplot(aes(estimate, reorder(label, -as.integer(sub("M", "", module))), color = contrast)) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high), position = position_dodge(width = 0.6), size = 0.25) +
  scale_color_manual(values = c("SCI vs non-SCI" = unname(sci_cols["SCI"]), "SCIa vs non-SCI" = unname(grp_cols["SCIa"]),
                                 "SCIb vs SCIa" = unname(grp_cols["SCIb"])), name = NULL,
                     labels = contrast_lab(urine$group)) +
  labs(x = "Module score difference (SD, 95% CI)", y = NULL) +
  guides(color = guide_legend(nrow = 2)) +
  theme(legend.position = "bottom") + ggtitle("Module scores by contrast")
# Fig_A2_urine_proteins, one full page: a volcano plots (full width), b significant proteins beside c the clustered
# correlations with modules, d module scores (full width). The panel files keep each panel at a legible size
# (c full width, so that every protein name can be read).
# In the page layout, protein names are set smaller in b and c (rows are narrower there) and the d legend is one row
fig2 <- f2a /
  ((f2b + theme(axis.text.y = element_text(size = 4)) |
    f2c + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 3.5),
                axis.text.y = element_text(size = 3.5))) + plot_layout(widths = c(1, 2.2))) /
  (f2d + guides(color = guide_legend(nrow = 1))) +
  plot_layout(heights = c(1, 2.1, 0.6)) + plot_annotation(tag_levels = "a")
ggsave(out_file("Fig_A2_urine_proteins.png"), fig2, width = 183, height = 247, units = "mm", dpi = 400)
save_panels("Fig_A2_urine_proteins.png", list(a = f2a, b = f2b, c = f2c, d = f2d),
            sizes = list(a = c(7.2, 4.2), b = c(7.2, 5.6), c = c(7.2, 7.2), d = c(7.2, 3)))

## ===== Analysis 3: excluded proteins, quantified or not, by group =====
# Proteins excluded by the primary LOD rule (Analysis 0) are not modeled as concentrations, but whether each
# value is quantified (at or above LOD) can still differ by group. Each cell is coded from the LOD matrix
# (0.3a): flagged TRUE (below LOD) = 0, flagged FALSE with a value = 1; missing cells are left out. Firth logistic regression per protein, three contrasts;
# detect_contrasts() and firth_contrasts() are in the setup. Fisher's exact test is kept as a check column.

## --- 3.1 Urine: adjusted for age, voiding and log2 urine creatinine (dilute urine pushes values below LOD) ---
excl_prot_u  <- setdiff(prot_all, prot_keep)
res_detect_u <- detect_contrasts(u_cl, urine, excl_prot_u, c("Age", "log2_crea"))
write.csv(res_detect_u, out_file("A3_excluded_proteins_quantified.csv"), row.names = FALSE)

## --- 3.2 Sensitivity: the same models without urine creatinine (age and voiding only) ---
res_detect_u_nocrea <- detect_contrasts(u_cl, urine, excl_prot_u, "Age")

## --- 3.3 Plasma: excluded plasma proteins, adjusted for age and voiding ---
excl_prot_p  <- setdiff(plasma_prot_all, plasma_prot)
res_detect_p <- detect_contrasts(p_cl, plasma, excl_prot_p, "Age")
write.csv(res_detect_p, out_file("A3_plasma_excluded_proteins_quantified.csv"), row.names = FALSE)

# Summary: proteins tested and q < 0.05 / q <= 0.1 per contrast, and the significant results
sum3 <- function(res, set) res |> group_by(contrast) |>
  summarize(proteins = n(), q05 = sum(q.value < 0.05, na.rm = TRUE), q10 = sum(q.value <= 0.1, na.rm = TRUE),
            .groups = "drop") |> mutate(set = set, .before = 1)
print(bind_rows(sum3(res_detect_u, "urine"), sum3(res_detect_u_nocrea, "urine, no creatinine"),
                sum3(res_detect_p, "plasma")))
print(bind_rows(urine = res_detect_u, plasma = res_detect_p, .id = "fluid") |> filter(q.value <= 0.1) |>
        dplyr::select(fluid, protein, contrast, quant_share_1, quant_share_2, OR, OR.low, OR.high, method, q.value) |>
        arrange(fluid, contrast, q.value), n = Inf)

## --- 3.4 Report: adjusted logistic regression per contrast (one row per protein and contrast) ---
# OR > 1: higher odds of being quantified in group 2 (SCI, SCIa, SCIb) than in group 1 (non-SCI, non-SCI, SCIa).
# Urine: primary model (age, voiding, log2 creatinine) beside the sensitivity model (age, voiding).
# Plasma: age and voiding. Firth estimates throughout; separation = TRUE where a group is all 0 or all 1
# (finite but imprecise OR; p.fisher, unadjusted, as a check).
grp_pairs <- list("SCI vs non-SCI" = c("non-SCI", "SCI"), "SCIa vs non-SCI" = c("non-SCI", "SCIa"),
                  "SCIb vs SCIa" = c("SCIa", "SCIb"))
fmt_or <- function(or, lo, hi) ifelse(is.na(or), "not estimable", sprintf("%.2f (%.2f-%.2f)", or, lo, hi))
a3_report <- function(res, fluid, adjusted) res |>
  transmute(fluid = fluid, contrast, protein,
            group_1 = map_chr(as.character(contrast), \(cn) grp_pairs[[cn]][1]), n_1,
            quantified_1_pct = round(100 * quant_share_1),
            group_2 = map_chr(as.character(contrast), \(cn) grp_pairs[[cn]][2]), n_2,
            quantified_2_pct = round(100 * quant_share_2),
            OR, OR.low, OR.high, OR_95CI = fmt_or(OR, OR.low, OR.high), test = method, separation,
            p.value, q.value, p.fisher, adjusted_for = adjusted)
a3_nocrea <- res_detect_u_nocrea |>
  transmute(contrast, protein, OR_95CI_nocrea = fmt_or(OR, OR.low, OR.high), test_nocrea = method,
            p.value_nocrea = p.value, q.value_nocrea = q.value)
a3_logistic <- bind_rows(
  a3_report(res_detect_u, "urine", "age, voiding, log2 creatinine") |> left_join(a3_nocrea, by = c("contrast", "protein")),
  a3_report(res_detect_p, "plasma", "age, voiding")) |>
  arrange(fluid == "plasma", contrast, p.value)
write.csv(a3_logistic, out_file("A3_logistic_report.csv"), row.names = FALSE)
print(a3_logistic |> dplyr::select(fluid, contrast, protein, n_1, n_2, quantified_1_pct, quantified_2_pct,
                                   OR_95CI, separation, q.value, q.value_nocrea), n = 30)

## ===== Figures: Analysis 3 (run after the Analysis 3 code) =====
# Protein order shared by both Analysis 3 figures: by the SCI vs non-SCI odds ratio (Firth), highest at the top;
# a protein without an estimate goes to the end that matches which group is quantified more often;
# ties broken by name. Computed once per fluid (a3_ord_u, a3_ord_p) and passed to both figures,
# so a protein sits on the same row in the quantified-share figure and the OR figure.
a3_order <- function(res) {
  o <- res |> filter(contrast == "SCI vs non-SCI") |>
    mutate(key = ifelse(is.na(OR), ifelse(quant_share_2 > quant_share_1, 1e6, 1e-6), OR)) |>
    arrange(key, desc(protein)) |> pull(protein)
  c(sort(setdiff(unique(res$protein), o), decreasing = TRUE), o)   # proteins with no SCI vs non-SCI row at the bottom
}
a3_ord_u <- if (nrow(res_detect_u) > 0) a3_order(res_detect_u) else character(0)
a3_ord_p <- if (nrow(res_detect_p) > 0) a3_order(res_detect_p) else character(0)
# Share of samples quantified (at or above LOD) per group for each excluded protein; * / . at the right =
# q < 0.05 / 0.05 <= q <= 0.1 for each contrast (Firth logistic regression). Rows in the order of the OR figure.
detect_fig <- function(cl, dat, prots, res, title, ord) {
  qd <- cl$long |>
    mutate(UI = type.convert(.data[[cl$id_col]], as.is = TRUE)) |>
    filter(protein %in% prots, status != "missing_other", UI %in% dat$UI) |>
    left_join(dplyr::select(dat, UI, group), by = "UI") |>
    group_by(protein, group) |> summarize(share = mean(!below_any), n = n(), .groups = "drop")
  ord_d <- unique(c(sort(setdiff(unique(qd$protein), ord), decreasing = TRUE), ord))
  qd    <- mutate(qd, protein = factor(protein, levels = ord_d))
  marks <- res |> mutate(protein = factor(protein, levels = ord_d), mark = sig_mark(q.value))
  fa <- ggplot(qd, aes(share, protein, color = group)) + geom_point(size = 1.6) +
    scale_color_manual(values = grp_cols, labels = n_lab(dat$group), name = NULL) +
    scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
    labs(x = "Samples quantified (at or above LOD)", y = NULL, title = title) +
    theme(legend.position = "bottom", axis.text.y = element_text(size = 6.5))
  fb <- ggplot(marks, aes(contrast, protein, label = mark)) + geom_text(size = 3) +
    scale_x_discrete(labels = c("SCI vs\nnon-SCI", "SCIa vs\nnon-SCI", "SCIb vs\nSCIa"), drop = FALSE) +
    labs(x = NULL, y = NULL, title = "q") +
    theme(axis.text.y = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
          axis.text.x = element_text(size = 6.5))
  list(plot = fa + fb + plot_layout(widths = c(4, 1)) +
         plot_annotation(caption = "q column: * q < 0.05; . 0.05 \u2264 q \u2264 0.1 (Firth logistic regression, BH per contrast); blank, q > 0.1",
                         theme = theme(plot.caption = element_text(size = 6.5, hjust = 0))),
       n = length(ord_d))
}
if (nrow(res_detect_u) > 0) {
  f3u <- detect_fig(u_cl, urine, excl_prot_u, res_detect_u, "Excluded urine proteins", a3_ord_u)
  ggsave(out_file("Fig_A3_excluded_proteins_quantified.png"), f3u$plot, width = 7.2,
         height = 1.8 + 0.14 * f3u$n, dpi = 400)
}

# Adjusted odds ratios of being quantified (Analysis 3.4), one panel per contrast; log scale, 95% CI.
# Axis fixed at 0.01-100: ORs or CI ends beyond it are drawn at the edge (triangle / arrow).
# Open circle = a group all quantified or all below LOD (separation): Firth OR, finite but imprecise.
# F = no estimate (the model could not be fitted, e.g. a protein never quantified in the set).
# * / . (q < 0.05 / 0.05 <= q <= 0.1) sit in a column at the right of each panel.
or_fig <- function(rep, dat, title, ord, lim = c(0.01, 100)) {
  sq   <- function(x) pmin(pmax(x, lim[1]), lim[2])
  x_q  <- lim[2] * 4                                    # column for the q marks
  d <- rep |>
    mutate(fisher   = is.na(OR),
           unstable = !fisher & separation,
           x_pt     = ifelse(fisher, 1, sq(OR)),
           off      = !fisher & (OR < lim[1] | OR > lim[2]),
           lo = sq(OR.low), hi = sq(OR.high),
           arr_lo = !fisher & OR.low < lim[1], arr_hi = !fisher & OR.high > lim[2],
           mark = sig_mark(q.value))
  d <- d |> mutate(protein = factor(protein, levels = unique(c(sort(setdiff(protein, ord), decreasing = TRUE), ord))),
                   contrast = factor(contrast_lab(dat$group)(as.character(contrast)),
                                     levels = contrast_lab(dat$group)(names(contrast_sets))))
  est <- filter(d, !fisher)
  ggplot(est, aes(y = protein)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey60") +
    { if (any(d$mark != "")) geom_vline(xintercept = lim[2] * 1.6, color = "grey85") } +   # q column only when it holds a mark
    geom_segment(aes(x = lo, xend = hi, yend = protein), color = "grey40") +
    geom_segment(data = filter(est, arr_hi), aes(x = lim[2] / 1.5, xend = lim[2], yend = protein),
                 arrow = arrow(length = unit(1.2, "mm")), color = "grey40") +
    geom_segment(data = filter(est, arr_lo), aes(x = lim[1] * 1.5, xend = lim[1], yend = protein),
                 arrow = arrow(length = unit(1.2, "mm")), color = "grey40") +
    geom_point(data = filter(est, !off), aes(x = x_pt, shape = unstable), size = 1.5, fill = "white") +
    geom_point(data = filter(est, off), aes(x = x_pt), shape = 17, size = 1.6) +
    geom_text(data = filter(d, fisher), aes(x = 1, label = "F"), size = 2.6, fontface = "bold") +
    geom_text(data = filter(d, mark != ""), aes(x = x_q, label = mark,
              vjust = ifelse(mark == "*", 0.75, 0.2)), size = 3.4) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21), guide = "none") +
    scale_x_log10(breaks = c(0.01, 0.1, 1, 10, 100), labels = c("0.01", "0.1", "1", "10", "100"),
                  limits = c(lim[1], x_q * 1.6), expand = c(0, 0), oob = scales::oob_keep) +
    facet_wrap(~contrast, nrow = 1) +
    labs(x = "Adjusted OR of being quantified (95% CI, log scale)", y = NULL, title = title,
         # caption names only the marks drawn in this figure
         caption = paste(c("n per group in panel titles (fewer where values are missing).",
                           if (any(d$mark != "")) "Right column: * q < 0.05; . 0.05 \u2264 q \u2264 0.1." else "No protein reached q \u2264 0.1 in any comparison.",
                           paste0("Firth logistic regression.",
                                  if (any(est$unstable)) " Open circle = a group all quantified or all below LOD (imprecise OR)." else "",
                                  if (any(d$fisher)) " F = no estimate." else ""),
                           if (any(est$off)) "Triangle = OR beyond the axis; arrow = CI beyond the axis."
                           else if (any(est$arr_lo | est$arr_hi)) "Arrow = CI beyond the axis."),
                         collapse = "\n")) +
    theme(axis.text.y = element_text(size = 6.5), plot.caption = element_text(size = 6.5, hjust = 0),
          panel.spacing.x = unit(4, "mm"))
}
rep_u <- filter(a3_logistic, fluid == "urine"); rep_p <- filter(a3_logistic, fluid == "plasma")
if (nrow(rep_u) > 0) ggsave(out_file("Fig_A3_logistic_OR.png"),
  or_fig(rep_u, urine, "Excluded urine proteins: age, voiding and log2 creatinine adjusted", a3_ord_u),
  width = 7.2, height = 2.2 + 0.15 * n_distinct(rep_u$protein), dpi = 400)
if (nrow(rep_p) > 0) ggsave(out_file("Fig_A3_plasma_logistic_OR.png"),
  or_fig(rep_p, plasma, "Excluded plasma proteins: age and voiding adjusted", a3_ord_p),
  width = 7.2, height = 2.2 + 0.15 * n_distinct(rep_p$protein), dpi = 400)

## ===== Analysis 4: clinical variables and the bacteriome / urinary proteins =====
cohort_vars <- c("Age", "CMV", "other_meds", "log2_CRP", "log2_pIgG", "log2_IgA1", "log2_Leucocytes",
                 "log2_Neutrophil", "log2_Eosinophil", "log2_Monocytes", "log2_Lymphocytes", "log2_NLR")
# Basophils are described only (A0_basophils.csv): too many zeros for a model
sci_vars    <- c("voiding", "bacteria", "prophylaxis", "level", "completeness", "duration", "Cause")
# Cohort variables are tested within each group (non-SCI, SCIa, SCIb) rather than in the whole cohort;
# SCI-specific variables are tested in SCI only. Covariates: age and voiding, dropping any covariate
# that does not vary within the stratum (e.g. voiding if all non-SCI void spontaneously).
groups4 <- c("non-SCI", "SCIa", "SCIb")
covs_ok <- function(d, covs) covs[vapply(covs, function(z) length(unique(na.omit(d[[z]]))) > 1, logical(1))]

## --- 4.1 Variance explained per variable (marginal PERMANOVA R2) ---
# Bacteriome: Bray-Curtis on log10 family abundance (bc, main); species level in A4_variance_explained_species.csv
var_r2 <- function(dist_obj, dat, vars, adjust) {
  dm <- as.matrix(dist_obj)
  map_dfr(vars, function(v) {
    keep <- !is.na(dat[[v]])
    d    <- droplevels(dat[keep, ])
    if (length(unique(d[[v]])) < 2) return(NULL)   # e.g. Cause has one known level
    dd   <- as.dist(dm[keep, keep])
    a    <- adonis2(reformulate(unique(c(covs_ok(d, setdiff(c(adjust, "voiding"), v)), v)), response = "dd"),
                    data = d, by = "margin", permutations = n_perm)
    tibble(variable = v, n = sum(keep), R2 = a[v, "R2"], p.value = a[v, "Pr(>F)"])
  })
}
sci_mp <- mp$SCI == "SCI"
sci_u  <- urine$SCI[cc_u] == "SCI"           # rows of d_u (complete cases)
d_u_sci <- as.dist(as.matrix(d_u)[sci_u, sci_u])
bc_sci  <- as.dist(as.matrix(bc)[sci_mp, sci_mp])
res_r2 <- bind_rows(
  map_dfr(groups4, function(g) {
    ib <- mp$group == g; iu <- urine$group[cc_u] == g
    bind_rows(
      var_r2(as.dist(as.matrix(bc)[ib, ib]), droplevels(mp[ib, ]), cohort_vars, "Age") |> mutate(layer = "bacteriome"),
      var_r2(as.dist(as.matrix(d_u)[iu, iu]), droplevels(urine[cc_u, ][iu, ]), cohort_vars, "Age") |>
        mutate(layer = "urine proteins")) |> mutate(set = g)
  }),
  var_r2(bc_sci, droplevels(mp[sci_mp, ]), sci_vars, "Age") |> mutate(layer = "bacteriome", set = "SCI only"),
  var_r2(d_u_sci, droplevels(urine[cc_u, ][sci_u, ]), sci_vars, "Age") |>
    mutate(layer = "urine proteins", set = "SCI only")) |>
  mutate(set = factor(set, levels = c("SCI only", groups4))) |>
  group_by(layer, set) |> mutate(q.value = p.adjust(p.value, "BH")) |> ungroup()
write.csv(res_r2, out_file("A4_variance_explained.csv"), row.names = FALSE)   # main: bacterial families
# Supplement: the bacteriome at species level (Bray-Curtis, log10, bc_sp from Analysis 1), same models
bc_sp_sci <- as.dist(as.matrix(bc_sp)[sci_mp, sci_mp])
res_r2_sp <- bind_rows(
  map_dfr(groups4, function(g) {
    ib <- mp$group == g
    var_r2(as.dist(as.matrix(bc_sp)[ib, ib]), droplevels(mp[ib, ]), cohort_vars, "Age") |> mutate(set = g)
  }),
  var_r2(bc_sp_sci, droplevels(mp[sci_mp, ]), sci_vars, "Age") |> mutate(set = "SCI only")) |>
  mutate(layer = "bacteriome, species", set = factor(set, levels = c("SCI only", groups4))) |>
  group_by(set) |> mutate(q.value = p.adjust(p.value, "BH")) |> ungroup()
write.csv(res_r2_sp, out_file("A4_variance_explained_species.csv"), row.names = FALSE)


# Stratum labels with the n behind each layer, taken from the results themselves (a range when some
# variables have missing values), e.g. "SCIa / bacteriome n = 18 / proteins n = 39-41"
set_lab_n <- function(res) {
  short <- c(bacteriome = "bacteriome", `bacterial families` = "bacteriome", species = "bacteriome",
             `urine proteins` = "proteins")
  nn <- res |> filter(!is.na(n)) |> mutate(l = factor(short[layer], levels = c("bacteriome", "proteins"))) |>
    group_by(set, l) |> summarize(lo = min(n), hi = max(n), .groups = "drop") |>
    mutate(t = sprintf("%s n = %d", l, hi)) |>   # largest n; smaller n per variable in the figure note (n_note)
    arrange(set, l) |> group_by(set) |> summarize(t = paste(t, collapse = "\n"), .groups = "drop")
  setNames(paste0(nn$set, "\n", nn$t), as.character(nn$set))
}

## --- 4.3 Feature-level associations ---
feat_assoc <- function(Y, dat, vars, adjust) {
  map_dfr(vars, function(v) map_dfr(colnames(Y), function(f) {
    if (length(unique(na.omit(dat[[v]]))) < 2) return(NULL)   # no variation in this stratum (e.g. other_meds in non-SCI)
    d <- dat; d$.y <- Y[, f]
    tryCatch({
      m <- lm(reformulate(unique(c(covs_ok(d, setdiff(c(adjust, "voiding"), v)), v)), ".y"), data = d)
      a <- car::Anova(m, type = 2)
      # beta per unit for numeric variables; for two-level factors the beta of the second level,
      # i.e. 0/1 coding with IC = 1 (spontaneous = 0) and prophylaxis yes = 1 (no = 0);
      # no single beta for factors with more than two levels (e.g. Cause)
      term <- if (is.numeric(d[[v]])) v else {
        lv <- levels(droplevels(factor(d[[v]])))
        if (length(lv) == 2) paste0(v, lv[2]) else NA_character_
      }
      ci   <- confint(m)
      crea <- "log2_crea" %in% names(coef(m)) && v != "log2_crea"   # raw-value models (4.4a): the creatinine term
      tibble(variable = v, feature = f, n = nobs(m), p.value = a[v, "Pr(>F)"],
             estimate  = if (is.na(term)) NA_real_ else coef(m)[[term]],
             conf.low  = if (is.na(term)) NA_real_ else ci[term, 1],
             conf.high = if (is.na(term)) NA_real_ else ci[term, 2],
             crea.estimate  = if (crea) coef(m)[["log2_crea"]] else NA_real_,
             crea.conf.low  = if (crea) ci["log2_crea", 1] else NA_real_,
             crea.conf.high = if (crea) ci["log2_crea", 2] else NA_real_,
             crea.p.value   = if (crea) a["log2_crea", "Pr(>F)"] else NA_real_)
    }, error = function(e) NULL)
  })) |> group_by(variable) |> mutate(q.value = p.adjust(p.value, "BH")) |> ungroup()
}
sci_mic <- mic$SCI == "SCI"
# Bacteriome features are bacterial families (log10 absolute abundance, log_fam from Analysis 1)
stopifnot(identical(rownames(log_fam), mic$SampleID))
# Cohort variables within each group: bacteriome rows of mic, protein rows of urine
by_group <- function(Ym, dat, Yu, datu, adjust_u = "Age", layer_m = "bacterial families") {
  map_dfr(groups4, function(g) {
    im <- dat$group == g; iu <- datu$group == g
    bind_rows(
      feat_assoc(Ym[im, , drop = FALSE], droplevels(dat[im, ]), cohort_vars, "Age") |> mutate(layer = layer_m),
      if (!is.null(Yu)) feat_assoc(Yu[iu, , drop = FALSE], droplevels(datu[iu, ]), cohort_vars, adjust_u) |>
        mutate(layer = "urine proteins")) |> mutate(set = g)
  })
}
res_feat <- bind_rows(
  by_group(log_fam, mic, as.matrix(urine[prot_keep]), urine),
  feat_assoc(log_fam[sci_mic, ], droplevels(mic[sci_mic, ]), sci_vars, "Age") |>
    mutate(layer = "bacterial families", set = "SCI only"),
  feat_assoc(as.matrix(urine[urine$SCI == "SCI", prot_keep]), droplevels(urine[urine$SCI == "SCI", ]), sci_vars, "Age") |>
    mutate(layer = "urine proteins", set = "SCI only")) |>
  mutate(set = factor(set, levels = c("SCI only", groups4)))
write.csv(res_feat, out_file("A4_feature_associations.csv"), row.names = FALSE)
check_prot_set(unique(res_feat$feature[res_feat$layer == "urine proteins"]), "A4 clinical associations")

## --- 4.4 Sensitivity analyses ---
# (a) urine proteins without creatinine normalization, with log urine creatinine as a covariate instead
# (b) bacteriome at species level instead of bacterial families
res_feat_sens <- bind_rows(
  map_dfr(groups4, function(g) {
    iu <- urine_nn$group == g
    feat_assoc(as.matrix(urine_nn[iu, prot_keep]), droplevels(urine_nn[iu, ]), cohort_vars, c("Age", "log2_crea")) |>
      mutate(layer = "urine proteins", set = g)
  }),
  feat_assoc(as.matrix(urine_nn[urine_nn$SCI == "SCI", prot_keep]), droplevels(urine_nn[urine_nn$SCI == "SCI", ]),
             sci_vars, c("Age", "log2_crea")) |>
    mutate(layer = "urine proteins", set = "SCI only"),
  by_group(log_ab, mic, NULL, NULL, layer_m = "species"),
  feat_assoc(log_ab[sci_mic, ], droplevels(mic[sci_mic, ]), sci_vars, "Age") |>
    mutate(layer = "species", set = "SCI only")) |>
  mutate(set = factor(set, levels = c("SCI only", groups4))) |>
  mutate(analysis = if_else(layer == "species", "Species instead of families",
                            "Non-normalized + log2 creatinine"),
         adjusted_for = if_else(layer == "species", "age, voiding", "age, voiding, log2 creatinine"))
write.csv(res_feat_sens, out_file("A4_feature_associations_sensitivity.csv"), row.names = FALSE)

# (c) Collinearity of the cohort clinical variables: Spearman rho between every pair, in all participants
#     with urine proteins and within each group (binary variables coded 0/1); VIF in all participants.
#     NLR is left out of the VIF because it is exactly log2 neutrophils - log2 lymphocytes (VIF infinite).
clin_num <- function(dd) {
  X <- as.data.frame(dd[, cohort_vars])
  X[] <- lapply(X, function(z) if (is.numeric(z)) z else as.numeric(factor(z)) - 1)
  X
}
coll4 <- map_dfr(c("all", groups4), function(g) {
  dd <- if (g == "all") urine else urine[urine$group == g, ]
  X  <- clin_num(dd)
  X  <- X[, vapply(X, function(z) length(unique(na.omit(z))) > 1, logical(1))]   # e.g. other_meds in non-SCI
  cm <- cor(X, use = "pairwise.complete.obs", method = "spearman")
  np <- crossprod(!is.na(as.matrix(X)))   # complete pairs per variable pair
  out <- as.data.frame(as.table(cm)) |> setNames(c("v1", "v2", "rho")) |>
    mutate(across(c(v1, v2), as.character), set = g, n = as.vector(np))
  bind_cols(out, rho_ci(out$rho, out$n)) |> mutate(across(c(conf.low, conf.high), ~ ifelse(v1 == v2, NA, .x)))
})
vif4 <- local({
  X <- clin_num(urine)
  X <- X[complete.cases(X), setdiff(cohort_vars, "log2_NLR")]
  tibble(variable = names(X),
         VIF = vapply(names(X), function(v) 1 / (1 - summary(lm(reformulate(setdiff(names(X), v), v), data = X))$r.squared),
                      numeric(1)))
})
write.csv(coll4, out_file("A4_clinical_collinearity.csv"), row.names = FALSE)
write.csv(vif4,  out_file("A4_clinical_vif.csv"), row.names = FALSE)
print(vif4)

## ===== Figures: Analysis 4 (run after the Analysis 4 code) =====
# Display names for variables (the data keep their column names)
var_lab4 <- function(x) dplyr::recode(x, bacteria = "Significant bacteriuria",
                                        voiding = "Voiding (IC = 1)", prophylaxis = "Prophylaxis (yes = 1)",
                                        level = "Level (T6 and above = 1)", completeness = "Completeness (complete = 1)",
                                        duration = "Time since injury", log2_Leucocytes = "Leukocytes",
                                        log2_Neutrophil = "Neutrophils", log2_Lymphocytes = "Lymphocytes", log2_NLR = "NLR",
                                        log2_Monocytes = "Monocytes", log2_Eosinophil = "Eosinophils", log2_CRP = "CRP",
                                        log2_pIgG = "Plasma IgG", CMV = "CMV seropositive", log2_IgA1 = "Urine IgA1",
                                        other_meds = "Other medication")
# Variable order in both panels: SCI variables, then age, the immune cells (leucocytes next to neutrophils,
# lymphocytes and the neutrophil-to-lymphocyte ratio), CRP, plasma IgG, CMV status, urine IgA1, other medication
var_order4 <- c(sci_vars, "Age",
                "log2_Leucocytes", "log2_Neutrophil", "log2_Lymphocytes", "log2_NLR", "log2_Monocytes", "log2_Eosinophil",
                "log2_CRP", "log2_pIgG", "CMV", "log2_IgA1", "other_meds")
# One layer per panel, so each stratum label carries that layer's own n, e.g. "SCIa (n = 17)"
# (the largest n when some variables have missing values; n_note lists the variables with fewer). Variance
# explained (a, b) uses pellets with bacterial load > 0 and complete protein rows; the feature-level models
# (c, d) use every sample with that layer
set_lab_1 <- function(res) {
  nn <- res |> filter(!is.na(n)) |> group_by(set) |> summarize(hi = max(n), .groups = "drop")
  setNames(sprintf("%s\n(n = %d)", nn$set, nn$hi), as.character(nn$set))
}
# Figure note for variables tested on fewer participants than the n in the stratum label,
# e.g. "SCI only, urine proteins: Level, Completeness n = 60"
n_note <- function(res) {
  d <- res |> filter(!is.na(n)) |> group_by(set, layer) |> mutate(hi = max(n)) |> ungroup() |>
    filter(n < hi) |> distinct(set, layer, variable, n) |>
    mutate(variable = factor(variable, levels = var_order4)) |> arrange(set, layer, variable) |>
    group_by(set, layer, n) |>
    summarize(v = paste(sub(" \\(.*", "", var_lab4(as.character(variable))), collapse = ", "), .groups = "drop")
  if (!nrow(d)) return("")
  paste0("\nLabels give the largest n; fewer for ", paste(sprintf("%s, %s: %s (n = %d)", d$set, d$layer, d$v, d$n), collapse = "; "), ".")
}
# Variance explained for one layer; variables listed top to bottom, so the y levels run in reverse
r2_panel <- function(lay, title, res = res_r2) {
  d <- filter(res, layer == lay) |> mutate(variable = factor(variable, levels = rev(var_order4)))
  ggplot(d, aes(R2, variable, fill = set)) + geom_col() +
    scale_y_discrete(labels = var_lab4) +
    # significance marks centered on the bar's row: * as text, q <= 0.1 as a dot (a "." glyph sits on the baseline)
    geom_text(aes(label = ifelse(sig_mark(q.value) == "*", "*", NA)), hjust = -0.3, vjust = 0.75, na.rm = TRUE) +
    geom_point(data = ~ filter(.x, sig_mark(q.value) == "."), aes(x = R2 + 0.03 * max(d$R2)),
               shape = 16, size = 0.7, show.legend = FALSE) +
    scale_x_continuous(n.breaks = 3, expand = expansion(mult = c(0, 0.15))) +
    facet_grid(set ~ ., scales = "free_y", space = "free_y", labeller = labeller(set = set_lab_1(d))) +
    scale_fill_manual(values = set_cols, guide = "none") +
    theme(axis.text.y = element_text(size = 6.5), strip.text.y = element_text(size = 7, angle = 0)) +
    labs(x = expression("Marginal " * R^2), y = NULL, title = title)
}
f4a <- r2_panel("bacteriome", "Bacterial families: variance explained")
f4b <- r2_panel("urine proteins", "Urine proteins: variance explained")
# Features (families, proteins) with at least one q < 0.05, against the variables with at least one hit;
# all of them are shown (no top-30 limit, so every protein named in the Results appears). Binary variables are coded 0/1 (IC = 1, prophylaxis = 1);
# variables with more than two categories have no single beta: gray tile, * if q < 0.05, . if q <= 0.1
hits4 <- filter(res_feat, q.value < 0.05)
keep_prot <- hits4 |> filter(layer == "urine proteins") |> group_by(feature) |>
  summarize(q = min(q.value), .groups = "drop") |> pull(feature)
top4 <- res_feat |>
  filter(variable %in% hits4$variable,
         (layer == "bacterial families" & feature %in% hits4$feature[hits4$layer == "bacterial families"]) |
         (layer == "urine proteins" & feature %in% keep_prot)) |>
  mutate(star = sig_mark(q.value), variable = factor(variable, levels = var_order4))
# Feature-level associations for one layer (an empty panel says so when the layer has no hit)
feat_panel <- function(lay, title, italic = FALSE, top = top4, res_all = res_feat) {
  d <- filter(top, layer == lay)
  if (nrow(d) == 0) return(ggplot() + annotate("text", x = 0, y = 0, label = "No feature with q < 0.05", size = 3) +
                             theme_void() + labs(title = title))
  ggplot(d, aes(variable, feature, fill = estimate)) +
    geom_tile(color = "white", linewidth = 0.2) +
    # marks centered in the tile: * as text, q <= 0.1 as a dot (a "." glyph sits on the baseline)
    geom_text(aes(label = ifelse(star == "*", "*", NA)), size = 3, vjust = 0.75, na.rm = TRUE) +
    geom_point(data = ~ filter(.x, star == "."), shape = 16, size = 0.7, show.legend = FALSE) +
    scale_fill_div("beta") +
    facet_grid(. ~ set, scales = "free", space = "free",
               labeller = labeller(set = set_lab_1(filter(res_all, layer == lay, feature %in% d$feature)))) +
    scale_x_discrete(labels = var_lab4) +
    # taxon names in italics, protein names upright
    scale_y_discrete(labels = function(x) parse(text = sprintf(if (italic) "italic('%s')" else "'%s'", x))) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6), axis.text.y = element_text(size = 6),
          strip.text.x = element_text(size = 7)) +
    labs(x = NULL, y = NULL, title = title)
}
f4c <- feat_panel("bacterial families", "Bacterial families: associations", italic = TRUE)
f4d <- feat_panel("urine proteins", "Urine proteins: associations")
# c and d show the same variables (columns), so tiles have the same size when each panel's height is set
# from its number of rows: row_in inches per feature; a and b take the remaining height
row_in <- 0.11
n_c <- max(1, n_distinct(top4$feature[top4$layer == "bacterial families"]))
n_d <- max(1, n_distinct(top4$feature[top4$layer == "urine proteins"]))
fig4 <- (f4a | f4b) / f4c / f4d +
  plot_layout(heights = unit(c(1, n_c * row_in, n_d * row_in), c("null", "in", "in"))) +
  plot_annotation(tag_levels = "a",
                  caption = paste0("* q < 0.05; . q \u2264 0.1. c, d: features and variables with at least one q < 0.05; IC, significant bacteriuria and prophylaxis coded 1.",
                                   n_note(bind_rows(res_r2, filter(top4, !is.na(estimate))))))
ggsave(out_file("Fig_A4_clinical.png"), fig4, width = 7.2, height = 9.5 + (n_c + n_d) * row_in, dpi = 400)   # a, b keep about 6.5 in
save_panels("Fig_A4_clinical.png", list(a = f4a, b = f4b, c = f4c, d = f4d),
            sizes = list(a = c(3.6, 6.5), b = c(3.6, 6.5), c = c(7.2, 2 + n_c * row_in), d = c(7.2, 2 + n_d * row_in)))

# Fig_A4_species (supplement): the bacteriome at species level. a variance explained (marginal PERMANOVA R2,
# Bray-Curtis on log10 species abundance), b species-level associations (species with at least one q < 0.05,
# against the variables with at least one hit), same models as the families in Fig_A4_clinical a and c
res_feat_sp <- filter(res_feat_sens, layer == "species")
hits4_sp <- filter(res_feat_sp, q.value < 0.05)
top4_sp <- res_feat_sp |>
  filter(variable %in% hits4_sp$variable, feature %in% hits4_sp$feature) |>
  mutate(star = sig_mark(q.value), variable = factor(variable, levels = var_order4))
f4sp_a <- r2_panel("bacteriome, species", "Species: variance explained", res = res_r2_sp)
f4sp_b <- feat_panel("species", "Species: associations", italic = TRUE, top = top4_sp, res_all = res_feat_sp)
h4sp_b <- 1.2 + 0.13 * max(1, n_distinct(top4_sp$feature))     # grows with the number of species shown
fig4sp <- f4sp_a / f4sp_b + plot_layout(heights = c(6.5, h4sp_b)) +
  plot_annotation(tag_levels = "a",
                  caption = paste0("* q < 0.05; . q \u2264 0.1. b: species and variables with at least one q < 0.05; IC, significant bacteriuria and prophylaxis coded 1.",
                                   n_note(bind_rows(res_r2_sp, top4_sp))))
ggsave(out_file("Fig_A4_species.png"), fig4sp, width = 7.2, height = 6.5 + h4sp_b + 0.4, dpi = 400)
save_panels("Fig_A4_species.png", list(a = f4sp_a, b = f4sp_b), sizes = list(a = c(7.2, 6.5), b = c(7.2, h4sp_b)))

# Sensitivity: (a) protein betas, main vs non-normalized; (b) hits per variable, families (main) vs species
s4 <- res_feat_sens |> filter(layer == "urine proteins") |>
  dplyr::select(variable, feature, set, est_s = estimate, q_s = q.value) |>
  inner_join(res_feat |> filter(layer == "urine proteins") |>
               dplyr::select(variable, feature, set, est_m = estimate, q_m = q.value),
             by = c("variable", "feature", "set")) |>
  filter(!is.na(est_m), !is.na(est_s))
# Agreement: Pearson r between main and sensitivity betas, per panel (all variables) and per variable
r_ci <- function(x, y) { ct <- cor.test(x, y); tibble(n = length(x), r = unname(ct$estimate),
                                                       r_low = ct$conf.int[1], r_high = ct$conf.int[2]) }
agree4 <- bind_rows(
  s4 |> group_by(set) |> group_modify(~ r_ci(.x$est_m, .x$est_s)) |> ungroup() |> mutate(variable = "all variables"),
  s4 |> group_by(set, variable) |> filter(n() > 3) |> group_modify(~ r_ci(.x$est_m, .x$est_s)) |> ungroup())
print(agree4, n = Inf)
f4s_a <- ggplot(s4, aes(est_m, est_s, color = q_m < 0.05 & q_s < 0.05)) + geom_abline(linetype = 2) +
  geom_point(size = 0.6) + facet_wrap(~ set, scales = "free", labeller = labeller(set = set_lab_n(filter(res_feat_sens, layer == "urine proteins")))) +
  geom_text(data = filter(agree4, variable == "all variables"),
            aes(x = -Inf, y = Inf, label = sprintf("r = %.2f", r)),
            hjust = -0.15, vjust = 1.4, size = 2.8, inherit.aes = FALSE) +
  scale_color_manual(values = sig_cols, labels = sig_labs, name = "q < 0.05 in both") +
  labs(x = "\u03b2, creatinine-normalized (main)", y = "\u03b2, non-normalized + log2 creatinine",
       title = "Urine proteins: creatinine handling")
n_hits <- bind_rows(filter(res_feat, layer == "bacterial families"), filter(res_feat_sens, layer == "species")) |>
  group_by(layer, set, variable) |> summarize(hits = sum(q.value < 0.05, na.rm = TRUE), .groups = "drop") |>
  group_by(variable) |> filter(any(hits > 0)) |> ungroup()
f4s_b <- ggplot(n_hits, aes(hits, variable, fill = layer)) + geom_col(position = position_dodge(preserve = "single")) +
  facet_wrap(~ set, scales = "free_y", labeller = labeller(set = set_lab_n(filter(res_feat_sens, layer == "species")))) + scale_y_discrete(labels = var_lab4) +
  scale_fill_manual(values = c("bacterial families" = "black", species = "gray65"), name = NULL) +
  scale_x_continuous(breaks = function(l) seq(0, floor(l[2]), by = 1)) +   # counts: whole-number ticks only
  labs(x = "Features with q < 0.05", y = NULL, title = "Bacteriome: families (main) vs species") +
  theme(legend.position = "bottom")
fig4s <- f4s_a / f4s_b + plot_layout(heights = c(1.2, 1)) +
  plot_annotation(tag_levels = "a", caption = sub("^\n", "", n_note(filter(res_feat_sens, layer %in% c("urine proteins", "species")))))
ggsave(out_file("Fig_A4_sensitivity.png"), fig4s, width = 7.2, height = 6.5, dpi = 400)
save_panels("Fig_A4_sensitivity.png", list(a = f4s_a, b = f4s_b), sizes = list(a = c(7.2, 3.4), b = c(7.2, 3)))

# Sensitivity: collinearity of the clinical variables. Spearman rho for each pair (lower triangle),
# in all participants with urine proteins and within each group; bold = |rho| >= 0.7
cl4 <- coll4 |>
  mutate(i1 = match(v1, var_order4), i2 = match(v2, var_order4)) |> filter(i1 > i2) |>
  mutate(v1 = factor(v1, levels = rev(var_order4)), v2 = factor(v2, levels = var_order4),
         set = factor(set, levels = c("all", groups4)))
set_lab_c <- with(distinct(cl4, set, n),
                  setNames(sprintf("%s (%d)", ifelse(set == "all", "All", as.character(set)), n), as.character(set)))
f4coll <- ggplot(cl4, aes(v2, v1, fill = rho)) + geom_tile(color = "white", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.1f", rho), fontface = ifelse(abs(rho) >= 0.7, "bold", "plain")), size = 1.8) +
  scale_fill_div("Spearman rho", limits = c(-1, 1)) +
  scale_x_discrete(labels = var_lab4) + scale_y_discrete(labels = var_lab4) +
  facet_wrap(~ set, ncol = 2, scales = "free", labeller = labeller(set = set_lab_c)) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6), axis.text.y = element_text(size = 6)) +
  labs(x = NULL, y = NULL, title = "Clinical variables: pairwise Spearman rho (bold = |rho| \u2265 0.7)")
ggsave(out_file("Fig_A4_collinearity.png"), f4coll, width = 7.2, height = 7.6, dpi = 400)

## ===== Analysis 4b: does urinary inflammation scale with bacterial load? (run after Analyses 1, 2b and 4) =====
# Each group (non-SCI, SCIa, SCIb) is analysed on its own; every model adjusts for age and voiding
# Needs: mic (SampleID, UI, load, log_load; Analysis 1), ab (species absolute abundance, cells/mL) and species_info
# (species sheet: species, gram, Family), log_fam (Analysis 1; rows = mic$SampleID), urine and urine_nn with
# prot_keep and log2_crea (Analysis 0/2), mod_scores (Analysis 2b; rows in the order of urine).
# Helpers: rob_assoc(), rob_compare(), run_contrasts(), sig_mark(), out_file(), save_panels(), grp_cols.
main_tables  <- union(main_tables, c("A4b_load_modules", "A4b_load_proteins", "A4b_contrast_attenuation",
                                     "A4b_bacterial_groups"))
main_figures <- union(main_figures, "Fig_A4b_load")

## --- 4b.0 Exposures and analysis set ---
sp4b   <- species_info |> mutate(species = trimws(species), gram = tolower(trimws(gram)), Family = trimws(Family)) |>
  filter(species %in% colnames(ab))
sum_sp <- function(keep) rowSums(ab[mic$SampleID, intersect(keep, colnames(ab)), drop = FALSE])
exp4b  <- tibble(SampleID = mic$SampleID,
                 log_load = mic$log_load,
                 log_gneg = log10(sum_sp(sp4b$species[sp4b$gram == "neg"]) + 1),
                 log_gpos = log10(sum_sp(sp4b$species[sp4b$gram == "pos"]) + 1),
                 log_ent  = log10(sum_sp(sp4b$species[sp4b$Family == "Enterobacteriaceae"]) + 1))

stopifnot(nrow(mod_scores) == nrow(urine))
mod_names <- colnames(mod_scores)
urine_m   <- bind_cols(dplyr::select(urine, -any_of(mod_names)), as.data.frame(mod_scores))
both4b <- mic |> dplyr::select(SampleID, UI, load) |>
  inner_join(exp4b, by = "SampleID") |>
  inner_join(dplyr::select(urine_m, UI, group, SCI, Age, voiding, bacteria, all_of(prot_keep), all_of(mod_names)),
             by = "UI") |>
  filter(complete.cases(Age, voiding))
both4b$group <- droplevels(both4b$group)
grp4b <- levels(both4b$group)
print(table(both4b$group, load_positive = both4b$load > 0))   # expected 72 in total
print(table(both4b$group, both4b$voiding))                    # voiding within each group

Ymod  <- as.matrix(both4b[mod_names])
Yprot <- as.matrix(both4b[prot_keep])
Xload <- cbind(log_load = both4b$log_load)

# Covariates that vary in a subset; one that is the same for everyone there cannot be adjusted for and is reported
vary4b <- function(v, d) {
  ok <- vapply(v, function(x) length(unique(na.omit(d[[x]]))) > 1, logical(1))
  if (any(!ok)) message("Analysis 4b, ", paste(unique(as.character(d$group)), collapse = "/"),
                        ": constant, not adjusted for: ", paste(v[!ok], collapse = ", "))
  v[ok]
}
# Linear models y ~ x + age + voiding (+ extra covariates) with 95% CI.
# BH within each exposure (fdr_by = "x": across outcomes) or within each outcome (fdr_by = "y": across exposures).
assoc4b <- function(Y, X, dat, covars = NULL, set, fdr_by = "x") {
  covars <- vary4b(union(c("Age", "voiding"), covars), dat)
  grid   <- expand.grid(y = colnames(Y), x = colnames(X), stringsAsFactors = FALSE)
  map_dfr(seq_len(nrow(grid)), function(i) {
    d  <- dat; d$.y <- Y[, grid$y[i]]; d$.x <- X[, grid$x[i]]
    m  <- lm(reformulate(c(".x", covars), ".y"), data = d)
    co <- summary(m)$coefficients
    if (!".x" %in% rownames(co))
      return(tibble(y = grid$y[i], x = grid$x[i], estimate = NA_real_, conf.low = NA_real_,
                    conf.high = NA_real_, p.value = NA_real_, n = nobs(m)))
    ci <- confint(m)
    tibble(y = grid$y[i], x = grid$x[i], estimate = co[".x", 1], conf.low = ci[".x", 1],
           conf.high = ci[".x", 2], p.value = co[".x", 4], n = nobs(m))
  }) |> group_by(.data[[fdr_by]]) |> mutate(q.value = p.adjust(p.value, "BH")) |> ungroup() |>
    mutate(set = set, adjusted_for = paste(covars, collapse = ", "))
}
# Run within each group; the result's column `group` names the group
by_group4b <- function(Y, X, covars = NULL, fdr_by = "x", set = "main") map_dfr(grp4b, function(g) {
  r <- both4b$group == g
  assoc4b(Y[r, , drop = FALSE], X[r, , drop = FALSE], droplevels(both4b[r, ]), covars, set, fdr_by) |>
    mutate(group = g, .before = 1)
}) |> mutate(group = factor(group, levels = grp4b))
# Do the load slopes differ between groups? F-test of y ~ x * group + age + voiding against the additive model
int4b <- function(Y, x, dat) map_dfr(colnames(Y), function(f) {
  d  <- dat; d$.y <- Y[, f]; d$.x <- x
  m0 <- lm(.y ~ .x + group + Age + voiding, data = d)
  m1 <- lm(.y ~ .x * group + Age + voiding, data = d)
  tibble(y = f, p.interaction = anova(m0, m1)[2, "Pr(>F)"])
})

## --- 4b.1 Module scores vs log10 load, within each group (main readout) ---
int4b_mod  <- int4b(Ymod, both4b$log_load, both4b)
res4b_mod  <- by_group4b(Ymod, Xload) |> left_join(int4b_mod, by = "y")
write.csv(res4b_mod, out_file("A4b_load_modules.csv"), row.names = FALSE)
print(res4b_mod)

## --- 4b.2 Each retained protein vs log10 load, within each group ---
res4b_prot <- by_group4b(Yprot, Xload) |>
  left_join(int4b(Yprot, both4b$log_load, both4b), by = "y") |>
  mutate(fold_per_10x = 2^estimate)   # fold change in protein/creatinine per 10-fold higher load
write.csv(res4b_prot, out_file("A4b_load_proteins.csv"), row.names = FALSE)
print(res4b_prot |> filter(q.value < 0.05) |> arrange(group, q.value))
print(res4b_prot |> group_by(group) |> summarize(q_below_0.05 = sum(q.value < 0.05, na.rm = TRUE)))

## --- 4b.3 How much of each group difference does load account for? ---
# Analysis 2 contrasts refitted in the 72 participants with a bacteriome, without and with log10 load
att4b <- map_dfr(c(mod_names, prot_keep), function(f) bind_rows(
  run_contrasts(both4b[[f]], both4b, "Age")               |> mutate(model = "age, voiding"),
  run_contrasts(both4b[[f]], both4b, c("Age", "log_load")) |> mutate(model = "age, voiding, log10 load")) |>
    mutate(outcome = f, family = if (f %in% mod_names) "module" else "protein")) |>
  group_by(model, contrast, family) |> mutate(q.value = p.adjust(p.value, "BH")) |> ungroup()
att4b_wide <- att4b |>
  dplyr::select(outcome, family, contrast, model, estimate, conf.low, conf.high, q.value) |>
  pivot_wider(names_from = model, values_from = c(estimate, conf.low, conf.high, q.value)) |>
  mutate(share_retained = `estimate_age, voiding, log10 load` / `estimate_age, voiding`)
write.csv(att4b_wide, out_file("A4b_contrast_attenuation.csv"), row.names = FALSE)
print(att4b_wide |> filter(family == "module"))

## --- 4b.4 Which bacterial groups? (within each group) ---
Xgrp <- as.matrix(both4b[c("log_gneg", "log_gpos", "log_ent")])
res4b_grp <- bind_rows(
  by_group4b(Ymod, Xgrp) |> mutate(model = "one bacterial group at a time"),
  # Gram-negative and Gram-positive load in one model, so each is adjusted for the other
  map_dfr(grp4b, function(g) {
    d  <- droplevels(both4b[both4b$group == g, ])
    cv <- vary4b(c("Age", "voiding"), d)
    map_dfr(mod_names, function(f) {
      d$.y <- d[[f]]
      m  <- lm(reformulate(c("log_gneg", "log_gpos", cv), ".y"), data = d)
      co <- summary(m)$coefficients; ci <- confint(m); tt <- c("log_gneg", "log_gpos")
      tibble(group = g, y = f, x = tt, estimate = co[tt, 1], conf.low = ci[tt, 1], conf.high = ci[tt, 2],
             p.value = co[tt, 4], n = nobs(m), set = "main",
             adjusted_for = paste(c(cv, "other Gram load"), collapse = ", "))
    }) |> group_by(x) |> mutate(q.value = p.adjust(p.value, "BH")) |> ungroup()
  }) |> mutate(group = factor(group, levels = grp4b), model = "Gram-negative and Gram-positive together"))
write.csv(res4b_grp, out_file("A4b_bacterial_groups.csv"), row.names = FALSE)
print(res4b_grp |> filter(q.value < 0.05))

# Families: each retained family (log10 absolute abundance) vs each module score; BH across families per module
fam4b <- log_fam[both4b$SampleID, , drop = FALSE]
# prevalence among these 72 from the absolute abundances (log_fam carries a pseudocount, so it is never 0)
fam4b <- fam4b[, colMeans(ab_fam_f[both4b$SampleID, colnames(fam4b), drop = FALSE] > 0) >= prev_min, drop = FALSE]
res4b_fam <- by_group4b(Ymod, fam4b, fdr_by = "y")
write.csv(res4b_fam, out_file("A4b_families_modules.csv"), row.names = FALSE)
print(res4b_fam |> filter(q.value < 0.05))

## --- 4b.5 Sensitivity analyses (within each group, all adjusted for age and voiding) ---
# (a) robust regression (MM-estimation), modules and proteins
main_all <- bind_rows(res4b_mod, res4b_prot)
Yall4b   <- cbind(Ymod, Yprot)
rob4b <- map_dfr(grp4b, function(g) {
  r  <- both4b$group == g; d <- droplevels(both4b[r, ]); cv <- vary4b(c("Age", "voiding"), d)
  map_dfr(colnames(Yall4b), function(f) {
    d$.y <- Yall4b[r, f]; d$.x <- d$log_load
    rr <- if (rob_tied(d$.y) > 0.5) rob_na(TRUE) else rob_row(rob_fit(reformulate(c(".x", cv), ".y"), d), ".x")
    mutate(rr, y = f, x = "log_load", .before = 1)
  }) |> mutate(q.value = p.adjust(p.value, "BH"), group = g, .before = 1)
}) |> mutate(group = factor(group, levels = grp4b))
write.csv(rob4b, out_file("A4b_load_robust.csv"), row.names = FALSE)
rob_compare(main_all, rob4b, "A4b urinary modules and proteins vs log10 load", c("y", "x"), by = "group")
# (b) zero-load samples left out; (c) non-normalized proteins with log2 creatinine as a covariate;
# (d) partial Spearman adjusted for age and voiding
pos4b <- both4b$load > 0
nn4b  <- both4b |> dplyr::select(UI, group, Age, voiding, log_load) |>
  inner_join(dplyr::select(urine_nn, UI, log2_crea, all_of(prot_keep)), by = "UI")
sens4b <- map_dfr(grp4b, function(g) {
  r  <- both4b$group == g; rp <- r & pos4b; d <- droplevels(both4b[r, ])
  dn <- droplevels(nn4b[nn4b$group == g, ])
  Z  <- model.matrix(reformulate(vary4b(c("Age", "voiding"), d)), d)[, -1, drop = FALSE]
  bind_rows(
    assoc4b(Yall4b[rp, ], Xload[rp, , drop = FALSE], droplevels(both4b[rp, ]), NULL, "Load > 0 only"),
    assoc4b(as.matrix(dn[prot_keep]), cbind(log_load = dn$log_load), dn, "log2_crea",
            "Non-normalized + log2 creatinine"),
    map_dfr(colnames(Yall4b), function(f) {
      pt <- ppcor::pcor.test(d$log_load, d[[f]], Z, method = "spearman")
      r <- pcor_row(pt); tibble(y = f, x = "log_load", estimate = r$rho, conf.low = r$conf.low,
                                conf.high = r$conf.high, p.value = r$p.value, n = r$n)
    }) |> mutate(q.value = p.adjust(p.value, "BH"), set = "Partial Spearman (rho)",
                 adjusted_for = paste(colnames(Z), collapse = ", "))) |>
    mutate(group = g, .before = 1)
}) |> mutate(group = factor(group, levels = grp4b))
write.csv(sens4b, out_file("A4b_load_sensitivity.csv"), row.names = FALSE)
# Agreement of each sensitivity analysis with the main estimates (Spearman for rho, which is on another scale)
print(sens4b |> inner_join(dplyr::select(main_all, group, y, est_main = estimate, q_main = q.value),
                           by = c("group", "y")) |>
        group_by(group, set) |>
        summarize(r = cor(estimate, est_main, use = "complete.obs", method = "spearman"),
                  hits_main = sum(q_main < 0.05, na.rm = TRUE),
                  held = sum(q_main < 0.05 & q.value < 0.05 & sign(estimate) == sign(est_main), na.rm = TRUE),
                  .groups = "drop"))

## --- 4b.6 Figure ---
nl4b     <- n_lab(both4b$group)
mod_long <- both4b |> dplyr::select(group, log_load, all_of(mod_names)) |>
  pivot_longer(all_of(mod_names), names_to = "module", values_to = "score")
f4ba <- ggplot(mod_long, aes(log_load, score, color = group)) +
  geom_point(size = 1, alpha = 0.6) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.6) +
  facet_wrap(~ module, nrow = 1,
             labeller = labeller(module = setNames(sprintf("%s\nslopes differ\n%s", int4b_mod$y,
                                                           p_eq(int4b_mod$p.interaction)), int4b_mod$y))) +
  scale_x_continuous(breaks = c(0, 5, 10)) +
  scale_color_manual(values = grp_cols, labels = nl4b) +
  labs(x = "log10 bacterial load (cells/mL + 1)", y = "Module score (SD)", color = NULL,
       caption = "Lines: unadjusted fit within each group, for display; adjusted slopes in c")
# Groups in which voiding is the same for everyone (adjusted for age only), named in the caption
const4b <- both4b |> group_by(group) |> summarize(k = n_distinct(voiding), lev = as.character(first(voiding))) |>
  filter(k == 1)
cap4b <- paste0("* q < 0.05; . q \u2264 0.1 (b, in the tile; c, right of each estimate)\nEach group fitted alone, adjusted for age and voiding",
                if (nrow(const4b)) paste0("\n(", paste(sprintf("%s: all %s, so age only", const4b$group, const4b$lev),
                                                     collapse = "; "), ")") else "")
lim4b <- max(abs(quantile(res4b_prot$estimate, c(0.02, 0.98), na.rm = TRUE)))
f4bb <- res4b_prot |>
  mutate(y = reorder(y, estimate, FUN = function(e) mean(e, na.rm = TRUE))) |>
  ggplot(aes(group, y, fill = estimate)) +
  geom_tile(color = "white", linewidth = 0.2) +
  geom_text(aes(label = sig_mark(q.value)), size = 4, vjust = 0.75) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       limits = c(-lim4b, lim4b), oob = scales::squish) +
  scale_x_discrete(labels = nl4b, expand = c(0, 0)) +
  theme(axis.text.y = element_text(size = 5), axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom", legend.key.width = unit(1.2, "cm")) +   # wide enough that the labels do not overlap
  guides(fill = guide_colorbar(title.position = "top")) +
  labs(x = NULL, y = NULL, fill = "Change in log2(protein/creatinine)\nper 10-fold higher load")
c4b <- bind_rows(res4b_mod |> mutate(x = "Total load"),
                 res4b_grp |> filter(model == "one bacterial group at a time")) |>
  mutate(x = factor(dplyr::recode(x, log_load = "Total load", log_gneg = "Gram-negative",
                                  log_gpos = "Gram-positive", log_ent = "Enterobacteriaceae"),
                    levels = c("Total load", "Gram-negative", "Gram-positive", "Enterobacteriaceae")),
         y = factor(y, levels = rev(mod_names)))
f4bc <- ggplot(c4b, aes(estimate, y, color = x)) +
  geom_vline(xintercept = 0, linetype = 2, color = "gray50") +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high), position = position_dodge(width = 0.7), size = 0.2) +
  geom_text(aes(x = max(conf.high, na.rm = TRUE) * 1.08, label = sig_mark(q.value)),
            position = position_dodge(width = 0.7), size = 2.8, vjust = 0.75, show.legend = FALSE) +
  facet_wrap(~ group, ncol = 1, labeller = as_labeller(nl4b)) +
  scale_color_manual(values = c(`Total load` = "black", `Gram-negative` = "#D55E00",
                                `Gram-positive` = "#56B4E9", Enterobacteriaceae = "#882255")) +
  guides(color = guide_legend(nrow = 2)) +
  theme(legend.position = "bottom") +
  labs(x = "Change in module score (SD)\nper 10-fold higher load (95% CI)", y = NULL, color = NULL,
       caption = cap4b)
fig4b <- (f4ba / ((f4bb | f4bc) + plot_layout(widths = c(1, 1.3)))) + plot_layout(heights = c(1, 2.4)) +
  plot_annotation(tag_levels = "a")
ggsave(out_file("Fig_A4b_load.png"), fig4b, width = 7.2, height = 10.5, dpi = 400)
save_panels("Fig_A4b_load.png", list(a = f4ba, b = f4bb, c = f4bc),
            sizes = list(a = c(7.2, 3.2), b = c(3.2, 7.2), c = c(4, 7.2)))

## ===== Analysis 5: Isolation Forest anomaly score, trained on non-SCI =====
# Needs from Analysis 0: urine (log2, creatinine-normalized, joined with meta), urine_nn,
# prot_keep, plasma, plasma_prot; helpers run_contrasts(); palette from setup.
if (!requireNamespace("isotree", quietly = TRUE)) install.packages("isotree")
library(isotree)

e8_n_seeds <- 20     # forests are random: average the score over 20 seeds
e8_k       <- 5      # folds for out-of-fold scores in non-SCI
e8_ntrees  <- 500
e8_fpr     <- 0.05   # threshold = 95th percentile of non-SCI out-of-fold scores

## --- 5.1 Features: age (and, for non-normalized values, log2 creatinine) removed; scaling estimated in non-SCI only ---
e8_features <- function(dat, prots, adj = "Age") {
  ref <- dat$group == "non-SCI"
  Z <- sapply(prots, function(p) {
    d   <- data.frame(x = dat[[p]], dat[adj])
    fit <- lm(reformulate(adj, "x"), data = d, subset = ref)
    r   <- d$x - predict(fit, newdata = d)
    s   <- mad(r[ref]); if (s == 0) s <- sd(r[ref])
    (r - median(r[ref])) / s
  })
  rownames(Z) <- dat$UI
  Z
}

## --- 5.2 Scores: each fold forest scores its held-out non-SCI and every SCI sample ---
e8_scores <- function(Z, ref) {
  idx_ref <- which(ref); idx_sci <- which(!ref)
  S <- matrix(NA_real_, nrow(Z), e8_n_seeds)
  for (s in seq_len(e8_n_seeds)) {
    set.seed(s)
    fold  <- sample(rep(seq_len(e8_k), length.out = length(idx_ref)))
    sci_s <- matrix(NA_real_, length(idx_sci), e8_k)
    for (f in seq_len(e8_k)) {
      tr <- idx_ref[fold != f]; te <- idx_ref[fold == f]
      m  <- isolation.forest(Z[tr, ], ntrees = e8_ntrees, sample_size = length(tr),
                             ndim = 1, seed = 1000 * s + f, nthreads = 1)
      S[te, s]   <- predict(m, Z[te, , drop = FALSE], type = "score")
      sci_s[, f] <- predict(m, Z[idx_sci, , drop = FALSE], type = "score")
    }
    S[idx_sci, s] <- rowMeans(sci_s)
  }
  rowMeans(S)
}

e8_run <- function(dat, prots, adj = "Age") {
  ref <- dat$group == "non-SCI"
  dat$anomaly <- e8_scores(e8_features(dat, prots, adj), ref)
  thr <- unname(quantile(dat$anomaly[ref], 1 - e8_fpr))
  dat$outlier <- dat$anomaly > thr
  attr(dat, "threshold") <- thr
  dat
}
e8    <- e8_run(urine,    prot_keep)   # primary: creatinine-normalized
e8_nn <- e8_run(urine_nn, prot_keep, c("Age", "log2_crea"))   # sensitivity: non-normalized, log2 creatinine removed

## --- 5.3 Are SCI samples outliers? ---
e8_outlier_tab <- function(d) {
  d2 <- bind_rows(d, filter(d, SCI == "SCI") |> mutate(group = "SCI")) |>
    mutate(group = factor(group, levels = c("non-SCI", "SCI", "SCIa", "SCIb")))
  d2 |> group_by(group) |>
    summarize(n = n(), flagged = sum(outlier), .groups = "drop") |>
    mutate(share   = flagged / n,
           ci.low  = map2_dbl(flagged, n, ~ binom.test(.x, .y)$conf.int[1]),
           ci.high = map2_dbl(flagged, n, ~ binom.test(.x, .y)$conf.int[2]),
           p_vs_5pct = ifelse(group == "non-SCI", NA,   # 5% in non-SCI by construction
                              map2_dbl(flagged, n, ~ binom.test(.x, .y, e8_fpr, alternative = "greater")$p.value)))
}
e8_tab    <- e8_outlier_tab(e8)
e8_tab_nn <- e8_outlier_tab(e8_nn)
print(e8_tab)   # unadjusted shares

# Odds of being flagged, adjusted for age and voiding (run_contrasts adds voiding): the three contrasts plus
# SCIb vs non-SCI (same group model, term groupSCIb), so every SCI group is compared with non-SCI
e8_sciB_vs_non <- function(d, covars, y = as.integer(d$outlier), family = binomial()) {   # also used for the score
  m  <- glm(reformulate(c("group", union(covars, "voiding")), ".y"),
            data = mutate(d, .y = y), family = family)
  co <- summary(m)$coefficients; ci <- confint.default(m)
  tibble(contrast = "SCIb vs non-SCI", estimate = co["groupSCIb", 1], conf.low = ci["groupSCIb", 1],
         conf.high = ci["groupSCIb", 2], p.value = co["groupSCIb", 4])
}
e8_contrast_levels <- c("SCI vs non-SCI", "SCIa vs non-SCI", "SCIb vs non-SCI", "SCIb vs SCIa")
res_e8_outlier_adj <- bind_rows(
  bind_rows(mutate(run_contrasts(as.integer(e8$outlier), e8, "Age", family = binomial()),
                   contrast = as.character(contrast)),
            e8_sciB_vs_non(e8, "Age")) |>
    mutate(features = "creatinine-normalized", adjusted_for = "age, voiding"),
  bind_rows(mutate(run_contrasts(as.integer(e8_nn$outlier), e8_nn, c("Age", "log2_crea"), family = binomial()),
                   contrast = as.character(contrast)),
            e8_sciB_vs_non(e8_nn, c("Age", "log2_crea"))) |>
    mutate(features = "non-normalized + log2 creatinine", adjusted_for = "age, voiding, log2 creatinine")) |>
  mutate(contrast = factor(contrast, levels = e8_contrast_levels),
         OR = exp(estimate), OR.low = exp(conf.low), OR.high = exp(conf.high)) |>
  group_by(features) |> mutate(q.value = p.adjust(p.value, "BH")) |> ungroup()   # BH across the four contrasts
print(res_e8_outlier_adj)

# Sensitivity (d): spontaneous voiders only, so voiding cannot confound SCI vs non-SCI
e8_spont <- filter(e8, voiding == "spontaneous")
m_spont  <- lm(anomaly ~ SCI + Age, data = e8_spont)
res_e8_spont <- tibble(n_nonSCI  = sum(e8_spont$SCI == "non-SCI"), n_SCI = sum(e8_spont$SCI == "SCI"),
                       share_SCI = mean(e8_spont$outlier[e8_spont$SCI == "SCI"]),
                       estimate  = coef(m_spont)["SCISCI"],
                       conf.low  = confint(m_spont)["SCISCI", 1], conf.high = confint(m_spont)["SCISCI", 2],
                       p.value   = summary(m_spont)$coefficients["SCISCI", 4])
print(res_e8_spont)

# Four contrasts on the score (the three plus SCIb vs non-SCI, as for the odds of being flagged), adjusted for
# age and voiding
res_e8_contrasts <- bind_rows(
  bind_rows(mutate(run_contrasts(e8$anomaly, e8, "Age"), contrast = as.character(contrast)),
            e8_sciB_vs_non(e8, "Age", e8$anomaly, gaussian())) |>
    mutate(features = "creatinine-normalized", adjusted_for = "age, voiding"),
  bind_rows(mutate(run_contrasts(e8_nn$anomaly, e8_nn, c("Age", "log2_crea")), contrast = as.character(contrast)),
            e8_sciB_vs_non(e8_nn, c("Age", "log2_crea"), e8_nn$anomaly, gaussian())) |>
    mutate(features = "non-normalized + log2 creatinine", adjusted_for = "age, voiding, log2 creatinine")) |>
  mutate(contrast = factor(contrast, levels = e8_contrast_levels)) |>
  group_by(features) |> mutate(q.value = p.adjust(p.value, "BH")) |> ungroup()   # BH across the four contrasts
print(res_e8_contrasts)

## --- 5.4 Bacteriuria within SCI ---
sci_e8 <- e8 |> filter(SCI == "SCI") |>
  mutate(bact = as.integer(group == "SCIb"), anomaly_z = as.numeric(scale(anomaly)))
m_bact <- glm(bact ~ anomaly_z + Age + voiding, data = sci_e8, family = binomial)
res_e8_bact <- tibble(term = "anomaly score (per SD)",
                      OR = exp(coef(m_bact)["anomaly_z"]),
                      conf.low  = exp(confint.default(m_bact)["anomaly_z", 1]),
                      conf.high = exp(confint.default(m_bact)["anomaly_z", 2]),
                      p.value = summary(m_bact)$coefficients["anomaly_z", 4], n = nobs(m_bact))
print(res_e8_bact)   # contrast 3 in res_e8_contrasts gives the same question as a group difference

## --- 5.5 Plasma proteins within SCI (partial Spearman) ---
pl_sci <- plasma |> filter(SCI == "SCI") |> dplyr::select(UI, all_of(plasma_prot)) |>
  inner_join(dplyr::select(sci_e8, UI, anomaly, Age, voiding, bact), by = "UI")
e8_plasma <- function(covs, label) map_dfr(plasma_prot, function(p) {
  ok <- complete.cases(pl_sci[[p]], pl_sci$anomaly, covs)
  pt <- ppcor::pcor.test(pl_sci$anomaly[ok], pl_sci[[p]][ok], covs[ok, , drop = FALSE],
                         method = "spearman")
  bind_cols(tibble(protein = p, adjusted_for = label), pcor_row(pt))
}) |> mutate(q.value = p.adjust(p.value, "BH"))
cov_main <- data.frame(Age = pl_sci$Age, IC = as.integer(pl_sci$voiding == "IC"))
res_e8_plasma <- bind_rows(
  e8_plasma(cov_main, "Age + voiding"),
  e8_plasma(cbind(cov_main, bact = pl_sci$bact), "Age + voiding + bacteriuria"))   # sensitivity (c)
print(filter(res_e8_plasma, q.value < 0.05))

## --- 5.6 Checks: creatinine and drivers (descriptive) ---
e8_crea <- tibble(features = c("creatinine-normalized", "non-normalized + log2 creatinine"),
                  rho_crea = c(cor(sci_e8$anomaly, sci_e8$log2_crea, method = "spearman"),
                               with(filter(e8_nn, SCI == "SCI"),
                                    cor(anomaly, log2_crea, method = "spearman"))))
print(e8_crea)   # a strong negative rho means the score partly reflects dilution

Z_sci <- e8_features(e8, prot_keep)[as.character(sci_e8$UI), ]   # UI is numeric: index by name, not position
res_e8_drivers <- tibble(protein = prot_keep,
                         rho_abs_z = apply(abs(Z_sci), 2, cor, y = sci_e8$anomaly, method = "spearman"),
                         median_z_flagged = apply(Z_sci[sci_e8$outlier, , drop = FALSE], 2, median)) |>
  (\(t) bind_cols(t, rho_ci(t$rho_abs_z, nrow(sci_e8)) |> rename(rho.low = conf.low, rho.high = conf.high)))() |>
  arrange(desc(rho_abs_z))
print(head(res_e8_drivers, 10))

## --- 5.7 Save ---
write.csv(dplyr::select(e8, UI, group, anomaly, outlier), out_file("A5_anomaly_scores.csv"), row.names = FALSE)
write.csv(bind_rows(mutate(e8_tab, features = "creatinine-normalized"),
                    mutate(e8_tab_nn, features = "non-normalized + log2 creatinine")),
          out_file("A5_outlier_share.csv"), row.names = FALSE)
write.csv(res_e8_contrasts, out_file("A5_contrasts.csv"), row.names = FALSE)
write.csv(res_e8_outlier_adj, out_file("A5_outlier_adjusted.csv"), row.names = FALSE)
write.csv(res_e8_spont,     out_file("A5_spontaneous_only.csv"), row.names = FALSE)
write.csv(res_e8_bact,      out_file("A5_bacteriuria.csv"), row.names = FALSE)
write.csv(res_e8_plasma,    out_file("A5_plasma.csv"), row.names = FALSE)
write.csv(res_e8_drivers,   out_file("A5_drivers.csv"), row.names = FALSE)
check_prot_set(unique(res_e8_drivers$protein), "A5 anomaly-score drivers")

## ===== Figures: Analysis 5 (run after the Analysis 5 code) =====
thr <- attr(e8, "threshold")
# * brackets for contrasts with q < 0.05 (age and voiding adjusted; main features): a anomaly score
# (A5_contrasts.csv) and b odds of being flagged (A5_outlier_adjusted.csv), each BH across four contrasts
# (SCIb vs non-SCI included)
e8_brackets <- function(res, x_pos, tier, top, step) {
  res |> filter(features == "creatinine-normalized", q.value < 0.05) |>
    mutate(contrast = as.character(contrast), x1 = x_pos[[1]][contrast], x2 = x_pos[[2]][contrast],
           y = top + step * tier[contrast], step = step)
}
e8a_sig <- e8_brackets(res_e8_contrasts,
                       list(c("SCI vs non-SCI" = 1, "SCIa vs non-SCI" = 1, "SCIb vs non-SCI" = 1, "SCIb vs SCIa" = 2),
                            c("SCI vs non-SCI" = 2.5, "SCIa vs non-SCI" = 2, "SCIb vs non-SCI" = 3, "SCIb vs SCIa" = 3)),
                       c("SCI vs non-SCI" = 3, "SCIa vs non-SCI" = 1, "SCIb vs non-SCI" = 4, "SCIb vs SCIa" = 2),
                       max(e8$anomaly, na.rm = TRUE), 0.09 * diff(range(e8$anomaly, na.rm = TRUE)))
e8b_sig <- e8_brackets(res_e8_outlier_adj,   # x: non-SCI, SCI, SCIa, SCIb
                       list(c("SCI vs non-SCI" = 1, "SCIa vs non-SCI" = 1, "SCIb vs non-SCI" = 1, "SCIb vs SCIa" = 3),
                            c("SCI vs non-SCI" = 2, "SCIa vs non-SCI" = 3, "SCIb vs non-SCI" = 4, "SCIb vs SCIa" = 4)),
                       c("SCI vs non-SCI" = 1, "SCIa vs non-SCI" = 2, "SCIb vs non-SCI" = 3, "SCIb vs SCIa" = 1), 1, 0.08)
fe8a <- strip_plot(e8, group, anomaly, "Anomaly score") + bracket_layers(e8a_sig) +
  geom_hline(yintercept = thr, linetype = "dashed", linewidth = 0.3) +
  annotate("text", x = Inf, y = -Inf, label = "dashed line: non-SCI 95th percentile",
           hjust = 1.05, vjust = -0.8, size = 2.5) +   # bottom right, clear of the brackets
  labs(caption = "* q < 0.05 (age, voiding; BH across the four contrasts)\nBracket ending between SCIa and SCIb: SCI (SCIa + SCIb) vs non-SCI") +
  theme(plot.caption = element_text(hjust = 0, size = 6.5)) +
  ggtitle("a  Anomaly score by group")
fe8b <- ggplot(e8_tab, aes(group, share, color = group)) +
  geom_hline(yintercept = e8_fpr, linetype = "dashed", linewidth = 0.3) +
  geom_pointrange(aes(ymin = ci.low, ymax = ci.high), size = 0.3) +
  scale_color_manual(values = c(grp_cols, SCI = unname(sci_cols["SCI"])), guide = "none") +
  scale_x_discrete(labels = n_lab(e8$group)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1.3), breaks = seq(0, 1, 0.25)) +
  bracket_layers(e8b_sig) +
  labs(x = NULL, y = "Flagged as outlier (95% CI)", caption = "* q < 0.05 (age, voiding; BH across the four contrasts)") +
  theme(plot.caption = element_text(hjust = 0, size = 6.5)) +
  ggtitle("b  Share above threshold")
fe8c <- res_e8_plasma |> filter(adjusted_for == "Age + voiding") |>
  mutate(protein = reorder(protein, rho),
         sig = factor(case_when(q.value < 0.05 ~ "q < 0.05", q.value <= 0.1 ~ "0.05 \u2264 q \u2264 0.1", TRUE ~ "q > 0.1"),
                      levels = c("q > 0.1", "0.05 \u2264 q \u2264 0.1", "q < 0.05"))) |>
  ggplot(aes(rho, protein, color = sig)) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_segment(aes(x = 0, xend = rho, yend = protein), linewidth = 0.3, show.legend = TRUE) +
  geom_point(size = 1.2, show.legend = TRUE) +   # show.legend = TRUE keeps a key for bands with no protein
  scale_color_manual(values = c(`q > 0.1` = "gray70", "0.05 \u2264 q \u2264 0.1" = "#E69F00", `q < 0.05` = "black"),
                     name = NULL, drop = FALSE) +
  labs(x = "Partial Spearman \u03c1 with anomaly score (SCI, age + voiding)", y = NULL) +
  theme(axis.text.y = element_text(size = 5)) +   # protein names smaller
  ggtitle("c  Plasma proteins")
fig_e8 <- (fe8a | fe8b) / fe8c + plot_layout(heights = c(1, 2.3))
ggsave(out_file("Fig_A5_isolation_forest.png"), fig_e8, width = 183, height = 235, units = "mm", dpi = 400)
save_panels("Fig_A5_isolation_forest.png", list(a = fe8a, b = fe8b, c = fe8c), sizes = list(c = c(7.2, 6.5)))

## ===== Analysis 5b: voiding method within SCI, adjusted for age and bacteriuria =====
# Needs: e8, e8_nn (Analysis 5); sci6(), voiding_effect() and suprapubic_ui come from the setup
e8v    <- sci6(e8)      # SCI only; bacteriuria as no / yes
e8v_nn <- sci6(e8_nn)
print(table(e8v$voiding, e8v$bacteriuria))

res_e8_voiding <- bind_rows(
  voiding_effect(e8v$anomaly, e8v) |>                       # covariates: bacteriuria + Age
    mutate(outcome = "anomaly score", set = "Main"),
  voiding_effect(as.integer(e8v$outlier), e8v, family = binomial()) |>
    mutate(outcome = "flagged (log odds)", set = "Main"),
  voiding_effect(e8v_nn$anomaly, e8v_nn, covars = c("bacteriuria", "Age", "log2_crea")) |>
    mutate(outcome = "anomaly score", set = "Non-normalized + log2 creatinine"))
if (!is.na(suprapubic_ui)) {
  e8v_sp <- filter(e8v, UI != suprapubic_ui)
  res_e8_voiding <- bind_rows(res_e8_voiding,
    voiding_effect(e8v_sp$anomaly, e8v_sp) |> mutate(outcome = "anomaly score", set = "No suprapubic"))
}
res_e8_voiding <- res_e8_voiding |>
  mutate(OR = ifelse(outcome == "flagged (log odds)", exp(estimate), NA))
print(res_e8_voiding)
write.csv(res_e8_voiding, out_file("A5b_voiding.csv"), row.names = FALSE)

## ===== Figures: Analysis 5b (run after the code above) =====
fe8v_a <- ggplot(e8v, aes(voiding, anomaly, color = voiding)) +
  geom_jitter(width = 0.15, height = 0, size = 1, alpha = 0.7) +
  stat_summary(fun = median, fun.min = median, fun.max = median, geom = "crossbar",
               width = 0.5, color = "black", linewidth = 0.4) +
  stat_summary(fun.data = function(v) data.frame(y = -Inf, label = sprintf("(%d)", length(v))),   # n per voiding group
               geom = "text", vjust = -0.5, size = 2.5, color = "black") +
  geom_hline(yintercept = attr(e8, "threshold"), linetype = "dashed", linewidth = 0.3) +
  facet_wrap(~ bacteriuria, labeller = labeller(bacteriuria = c(no = sprintf("SCIa (%d), no bacteriuria", sum(e8v$bacteriuria == "no")),
                                                               yes = sprintf("SCIb (%d), bacteriuria", sum(e8v$bacteriuria == "yes"))))) +
  scale_color_manual(values = voiding_cols, guide = "none") +
  labs(x = NULL, y = "Anomaly score") + ggtitle("a  Anomaly score by voiding")
fe8v_b <- res_e8_voiding |> filter(outcome == "anomaly score") |>
  mutate(set = factor(set, levels = rev(c("Main", "Non-normalized + log2 creatinine", "No suprapubic")))) |>
  ggplot(aes(estimate, set, color = set)) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high), size = 0.3) +
  scale_color_manual(values = sens_cols, guide = "none") +
  labs(x = "IC \u2212 spontaneous, anomaly score (95% CI)\nadjusted for age and bacteriuria", y = NULL) +
  ggtitle("b  Adjusted voiding effect")
fig_e8v <- fe8v_a + fe8v_b + plot_layout(widths = c(1.6, 1))
ggsave(out_file("Fig_A5b_voiding.png"), fig_e8v, width = 183, height = 80, units = "mm", dpi = 400)
save_panels("Fig_A5b_voiding.png", list(a = fe8v_a, b = fe8v_b))

## ===== Analysis 5c: urine vs plasma proteins =====
up     <- inner_join(urine, dplyr::select(plasma, UI, all_of(plasma_prot)),
                     by = "UI", suffix = c("_urine", "_plasma"))
common <- intersect(prot_keep, plasma_prot)
# the join suffixes every protein measured in both fluids, including urine proteins excluded by the LOD rule
ucol   <- ifelse(prot_keep %in% plasma_prot, paste0(prot_keep, "_urine"), prot_keep)
pcol   <- ifelse(plasma_prot %in% prot_all, paste0(plasma_prot, "_plasma"), plasma_prot)
cat("Urine-plasma pairs:", nrow(up), " proteins in both:", length(common), "\n")

## --- 5c.1 Matched proteins: partial Spearman (Age; urine creatinine-normalized), pooled and per group ---
res_match <- map_dfr(common, function(p) {
  x <- up[[paste0(p, "_plasma")]]
  y <- up[[paste0(p, "_urine")]]
  z <- cbind(Age = up$Age, IC = as.numeric(up$voiding == "IC"))
  pooled <- pcor.test(x, y, cbind(z, model.matrix(~ group, up)[, -1]), method = "spearman")
  per_group <- map_dfr(group_levels, function(g) {
    k  <- up$group == g
    zk <- z[k, apply(z[k, , drop = FALSE], 2, sd) > 0, drop = FALSE]   # non-SCI: voiding constant
    pt <- pcor.test(x[k], y[k], zk, method = "spearman")
    bind_cols(tibble(group = g), pcor_row(pt))
  })
  m  <- lm(y ~ x + group + Age + voiding, data = up)
  mi <- lm(y ~ x * group + Age + voiding, data = up)
  bind_rows(bind_cols(tibble(group = "pooled"), pcor_row(pooled)), per_group) |>
    mutate(protein = p, p.interaction = anova(m, mi)[2, "Pr(>F)"])
}) |> group_by(group) |> mutate(q.value = p.adjust(p.value, "BH")) |> ungroup()
write.csv(res_match, out_file("A5c_urine_plasma_matched.csv"), row.names = FALSE)

## --- 5c.2 Plasma group differences (same contrasts as Analysis 2, no creatinine) ---
res_plasma <- map_dfr(plasma_prot, ~ run_contrasts(plasma[[.x]], plasma, "Age") |>
                        mutate(protein = .x)) |> add_fdr()
write.csv(res_plasma, out_file("A5c_plasma_proteins.csv"), row.names = FALSE)

## --- 5c.5 Sensitivity analyses ---
# (a) matched proteins with non-normalized urine values and log urine creatinine as a covariate
up_nn <- inner_join(urine_nn, dplyr::select(plasma, UI, all_of(plasma_prot)),
                    by = "UI", suffix = c("_urine", "_plasma"))
res_match_nn <- map_dfr(common, function(p) {
  x  <- up_nn[[paste0(p, "_plasma")]]
  y  <- up_nn[[paste0(p, "_urine")]]
  z  <- cbind(Age = up_nn$Age, IC = as.numeric(up_nn$voiding == "IC"), log2_crea = up_nn$log2_crea,
              model.matrix(~ group, up_nn)[, -1])
  pt <- pcor.test(x, y, z, method = "spearman")
  bind_cols(tibble(protein = p, group = "pooled"), pcor_row(pt))
}) |> mutate(q.value = p.adjust(p.value, "BH"), adjusted_for = "age, voiding, group, log2 creatinine")

## --- Reproducibility ---
# Package versions for the methods. sessionInfo() stops with 'x[["Version"]] subscript out of bounds' when an
# installed package's DESCRIPTION cannot be read (e.g. a package updated or removed while R was running);
# then the versions are listed one by one instead
si <- tryCatch(capture.output(sessionInfo()), error = function(e) {
  pk <- sort(union(loadedNamespaces(), .packages()))
  v  <- vapply(pk, function(p) tryCatch(as.character(packageVersion(p)), error = function(e2) "unknown"), character(1))
  c(R.version.string, paste("Platform:", R.version$platform), "",
    paste0("Loaded packages (sessionInfo() failed: ", conditionMessage(e), "):"), paste(" ", pk, v))
})
writeLines(si, out_file("sessionInfo.txt"))

## ===== Figures: Analysis 5c (run after the Analysis 5c code) =====
# a: per-group coupling only (the pooled rho stays in A5_urine_plasma_matched.csv and the sensitivity figure)
# colored by group when the partial rho has q <= 0.05 within that group, gray otherwise (dodge stays by group)
f5a <- ggplot(filter(res_match, group != "pooled") |>
                mutate(col = if_else(q.value <= 0.05, as.character(group), "q > 0.05")),
              aes(protein, rho, group = group, color = col, shape = group)) + geom_hline(yintercept = 0) +
  # thin gray dashed lines between proteins, so each protein's three points read as one set
  geom_vline(xintercept = seq_len(n_distinct(res_match$protein) - 1) + 0.5,
             linetype = "dashed", linewidth = 0.25, color = "gray70") +
  geom_point(position = position_dodge(width = 0.6), size = 1.5, show.legend = TRUE) +   # TRUE: keys for unused colors too
  # shape tells the groups apart even when gray; every color key is shown, used or not
  scale_shape_manual(values = c(16, 17, 15), name = NULL, labels = n_lab(up$group)) +
  scale_color_manual(values = c(grp_cols[group_levels], `q > 0.05` = "gray75"), name = "q \u2264 0.05:",
                     limits = c(group_levels, "q > 0.05"), drop = FALSE) +
  guides(color = guide_legend(order = 2, override.aes = list(shape = 15, size = 2.5)),   # keys drawn even when unused
         shape = guide_legend(order = 1)) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), legend.position = "top",
        legend.title = element_text(size = 8), legend.text = element_text(size = 8),
        panel.grid.major.x = element_blank()) +
  labs(x = NULL, y = "Partial Spearman rho\n(urine vs plasma)", title = "Urine-plasma coupling per protein")
# One panel: urine-plasma coupling per protein
ggsave(out_file("Fig_A5c_plasma.png"), f5a, width = 7.2, height = 3.4, dpi = 400)

# Sensitivity: pooled urine-plasma rho, main vs non-normalized
s5 <- inner_join(filter(res_match, group == "pooled") |> dplyr::select(protein, rho_m = rho, q_m = q.value),
                 dplyr::select(res_match_nn, protein, rho_s = rho, q_s = q.value), by = "protein")
f5s_a <- ggplot(s5, aes(rho_m, rho_s, color = q_m < 0.05 & q_s < 0.05)) + geom_abline(linetype = 2) +
  geom_hline(yintercept = 0, color = "gray85") + geom_vline(xintercept = 0, color = "gray85") +
  geom_point(size = 1.2) + scale_color_manual(values = sig_cols, labels = sig_labs, name = "q < 0.05 in both") +
  labs(x = "rho, creatinine-normalized urine (main)", y = "rho, non-normalized + log2 creatinine",
       title = "Urine-plasma coupling") + theme(legend.position = "bottom")
fig5s <- f5s_a
ggsave(out_file("Fig_A5c_sensitivity.png"), fig5s, width = 4, height = 3.8, dpi = 400)

## ===== Export: results workbook and manifest (run after all analyses) =====
if (!requireNamespace("writexl", quietly = TRUE)) install.packages("writexl")


# Manifest: every file under out_dir, plus main outputs that were expected but not written
files <- list.files(out_dir, recursive = TRUE, full.names = TRUE)
files <- files[!grepl("A1_maaslin2/", files) & !basename(files) %in% c("manifest.csv", "results_tables.xlsx")]
manifest <- tibble(file     = basename(files),
                   folder   = dirname(files),
                   analysis = str_match(file, "^(?:Fig_)?(A[0-9][a-d]?|E[0-9]+)")[, 2],
                   tier     = case_when(grepl("/main", folder) ~ "main",
                                        grepl("/supplementary", folder) ~ "supplementary",
                                        grepl("/qc", folder) ~ "qc", TRUE ~ "other"),
                   written  = format(file.mtime(files), "%Y-%m-%d %H:%M"))
expected <- c(paste0(main_tables, ".csv"), paste0(main_figures, ".png"))
missing  <- setdiff(expected, manifest$file)
manifest <- bind_rows(manifest,
                      tibble(file = missing, folder = NA_character_, tier = "main", written = "NOT WRITTEN",
                             analysis = str_match(missing, "^(?:Fig_)?(A[0-9][a-d]?|E[0-9]+)")[, 2])) |>
  arrange(analysis, tier, file)
write.csv(manifest, file.path(out_dir, "manifest.csv"), row.names = FALSE)
if (length(missing)) { cat("Main outputs not written yet:\n"); print(missing) } else cat("All main outputs written.\n")

# Workbook of main tables, rounded for reading (CSV files keep full precision): p- and q-value columns as
# reported (<0.001 below 0.001, fmt_pq), other numbers to 3 significant digits
main_csv <- list.files(file.path(out_dir, "tables", "main"), pattern = "\\.csv$", full.names = TRUE)
sheets <- lapply(main_csv, function(f) {
  d  <- read.csv(f, check.names = FALSE)
  pq <- names(d)[is_pq_col(names(d)) & vapply(d, is.double, logical(1))]   # p.value, q.value, p, dispersion.p, ...
  mutate(d, across(all_of(pq), fmt_pq), across(where(is.double), ~ signif(.x, 3)))
})
names(sheets) <- substr(tools::file_path_sans_ext(basename(main_csv)), 1, 31)
writexl::write_xlsx(sheets, file.path(out_dir, "results_tables.xlsx"))
cat("Workbook:", length(sheets), "sheets\n")
