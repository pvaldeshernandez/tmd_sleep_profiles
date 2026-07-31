# ==============================================================================
# 01_analysis.R — the complete statistical analysis of the sleep-severity
#                 profile paper, in the order the manuscript reports it.
#
# WHAT THIS SCRIPT DOES
#   Runs every analysis whose result appears in the Manuscript, Table 1, Table 2
#   or the Supplemental Material, and writes each result to outputs/ as a CSV.
#   Nothing more: the analyses that were removed from the paper by decision
#   (cluster-validity battery, continuous PSQI moderation, sex-stratified models,
#   supplementary Figures S1-S4) are deliberately absent.
#
#   It contains NO statistics of its own. Every model, test and summary is a call
#   into the shared libraries; this script only chooses the variables, states the
#   sample each result is computed on, and writes the result out. That is what
#   makes a number in outputs/ traceable to exactly one library function.
#
#   Section 1  Participants ......... sample cascade 84 -> 80 -> 79, Table 1,
#                                     Sex x TMD chi-square (N = 84)
#   Section 2  Stage 1a / 1b ........ PSQI PCA, Ward k = 3, exclusion of the
#                                     4-member cluster, profile summary
#   Section 3  Stage 1c ............. one-way ANOVAs on the PSQI components
#   Section 4  Stage 2 .............. Profile x TMD composition chi-square
#   Section 5  Stage 3a ............. correlation structure of the eleven
#                                     outcomes, STAI-Trait exclusion
#   Section 6  Stage 3a ............. ten-outcome MANCOVA (Table S1), KMO,
#                                     parallel analysis (Table S2), one-factor
#                                     maximum-likelihood EFA (Table S3)
#   Section 7  Stage 3b ............. composite domains, transform selection,
#                                     four-domain MANCOVA (Table 2)
#   Section 8  Stage 3b ............. adjusted means and simple effects on
#                                     general distress
#   Section 9  Limitations check .... pressure pain thresholds by profile
#
# READS
#   codes/00_*.R      the shared libraries: constants, I/O, and every statistical
#                     function used below
#   data/<one>.xlsx   the restricted input spreadsheet, located by sp_data_file()
#
# WRITES  (27 CSV files in outputs/, all of them aggregate; no participant-level
#          value is ever written out of data/ -- see the note in .gitignore)
#   Section 1  01_sample_cascade.csv, 01_table1_sample_characteristics.csv,
#              01_sex_by_group_chisq.csv
#   Section 2  02_pca_eigenvalues.csv, 02_pca_loadings.csv,
#              02_cluster_solution.csv, 02_profile_summary.csv,
#              02_c4_invariance.csv
#   Section 3  03_psqi_anovas.csv
#   Section 4  04_profile_composition_chisq.csv
#   Section 5  05_outcome_set.csv, 05_correlation_matrix_11.csv,
#              05_correlation_summary.csv, 05_correlation_blocks.csv,
#              05_stai_exclusion.csv
#   Section 6  06_mancova10_multivariate.csv, 06_tableS1_univariate.csv,
#              06_kmo.csv, 06_tableS2_parallel.csv, 06_tableS3_loadings.csv,
#              06_efa_summary.csv
#   Section 7  07_composite_domains.csv, 07_mancova4_multivariate.csv,
#              07_table2_univariate.csv
#   Section 8  08_gsi_adjusted_means.csv, 08_gsi_simple_effects.csv
#   Section 9  09_ppt_by_profile.csv
#
#   No figures. Plotting lives in the figure script, which reads these CSVs.
#
# HOW TO RUN  (from any working directory; the repo root is resolved from the
#              path of this file, or from $SP_REPRO_ROOT if it is set)
#   module load R/4.5
#   Rscript codes/01_analysis.R
#   # or, with preflight checks and a timestamped log:
#   bash codes/run_all.sh
#
# DETERMINISM
#   set.seed(SP_SEED) is called once, below. The only consumer of the random
#   number generator is the parallel analysis in Section 6, which takes and
#   re-sets its own seed. Two clean runs produce byte-identical CSVs.
# ==============================================================================


# ── Shared libraries ─────────────────────────────────────────────────────────
# The libraries are the codes/00_*.R files, sourced in sorted order. They are
# globbed rather than named one by one so that splitting or renaming a library
# cannot silently leave this script sourcing only half of the pipeline.
# This block has to resolve its own directory, because the path helper it is
# looking for (sp_paths) is defined in the very files being sourced.
.sp_codes_dir <- local({
  cli <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", cli, value = TRUE)
  if (length(hit)) {
    dirname(normalizePath(sub("^--file=", "", hit[1])))
  } else if (nzchar(Sys.getenv("SP_REPRO_ROOT"))) {
    file.path(Sys.getenv("SP_REPRO_ROOT"), "codes")
  } else {
    getwd()
  }
})
.sp_libs <- sort(list.files(.sp_codes_dir, pattern = "^00_.*\\.R$", full.names = TRUE))
if (length(.sp_libs) == 0L) {
  stop("No 00_*.R library found in ", .sp_codes_dir,
       "\nRun this script from the reproduction repo, or set SP_REPRO_ROOT.")
}
invisible(lapply(.sp_libs, source))

paths <- sp_paths()
set.seed(SP_SEED)
sp_log("01_analysis.R | libraries: %s", paste(basename(.sp_libs), collapse = ", "))


# ── Names this script fixes, and nothing else ────────────────────────────────
# Variable SETS all come from the library constants. What is set here is only
# how those sets are used in this particular script: which column is a design
# factor, which is a covariate, and how each outcome is labeled in a table.

# The profile column that sp_derive_profiles() adds to the participant frame.
# It is the first design factor in every model below; TMD status is the second.
PROFILE    <- "Profile"
FACTORS    <- c(PROFILE, SP_GROUP)
COVARIATES <- c(SP_AGE, SP_SEX)

# Methods-level choices that the paper states explicitly, so they are named here
# and passed to the library rather than left to a default.
K_CLUSTERS      <- 3L   # cut of the Ward dendrogram
MIN_CLUSTER_N   <- 4L   # clusters this small are not a position on the severity continuum
N_SIMPLE_EFFECTS <- 4L  # planned contrasts decomposing the interaction (Bonferroni family)

# ── Column names, taken from the constants through the library's accessor ────
# EVERY variable-set constant in lib_data.R is a NAMED vector: the NAMES are the
# spreadsheet columns and the VALUES are the manuscript labels. sp_cols() takes
# the column side. These bare-name vectors exist so that the sections below can
# index a data frame directly; using a constant unconverted would select columns
# by their LABEL ("General Distress (GSI)") and fail, or — worse for a set that
# happens to resolve — select the wrong ones.
OUTCOMES_11 <- sp_cols(SP_OUTCOMES_11)   # the correlation-matrix set
OUTCOMES_10 <- sp_cols(SP_OUTCOMES_10)   # ... after the STAI-Trait exclusion
COMPOSITES  <- sp_cols(SP_COMPOSITES)    # the four composite domains
GSI         <- sp_cols(SP_GSI)           # the held-out anchor / primary outcome
STAI        <- sp_cols(SP_STAI)
PANAS_PA    <- sp_cols(SP_PANAS_PA)
PANAS_NA    <- sp_cols(SP_PANAS_NA)

# Display labels for the eleven candidate outcomes, keyed by column name. The
# SCL-90-R, BVS and PANAS constants already carry their published labels; only
# STAI-Trait is relabeled here, from the library's "STAI Trait Anxiety" to the
# "STAI-Trait" that Table S1 and Figure 4 print.
OUTCOME_LABELS <- c(SP_SCL_SUBSCALES,
                    SP_BVS_SUBSCALES,
                    SP_PANAS_PA,
                    SP_PANAS_NA,
                    setNames("STAI-Trait", STAI))

# Display helper for progress lines. Every fractional number printed by this
# script keeps its leading zero (0.002, not .002); "%.Nf" does that natively.
fmt_p <- function(p) if (is.na(p)) "NA" else if (p < 0.001) "< 0.001" else sprintf("%.3f", p)


# ── Input ────────────────────────────────────────────────────────────────────
data_file <- sp_data_file(paths)
raw       <- sp_load_raw(data_file)
sp_log("input: %s (%d rows)", basename(data_file), nrow(raw))

# Sex is coded 1/2 in the spreadsheet and 1 = FEMALE. The mapping is not
# arbitrary and is not guessed here: sp_load_raw() applies SP_SEX_LEVELS, and the
# check that fixes it is Table 1 -- 24 of the 32 TMD participants (75%) are
# female, consistent with the female predominance of TMD. The reversed mapping
# would make the TMD group 75% male.
stopifnot(is.factor(raw[[SP_SEX]]),
          identical(levels(raw[[SP_SEX]]), unname(SP_SEX_LEVELS)))


# ── The sleep-severity profiles, and the three analysis frames ───────────────
# The derivation is REPORTED in Section 2; it is run here because the sample
# cascade in Section 1 depends on its result. It is deterministic and sub-second.
prof <- sp_derive_profiles(raw,
                           component_cols = names(SP_PSQI_COMPONENTS),
                           severity_col   = SP_PSQI_TOTAL,
                           k              = K_CLUSTERS,
                           min_cluster_n  = MIN_CLUSTER_N,
                           labels         = SP_PROFILE_LABELS,
                           seed           = SP_SEED)
stopifnot(PROFILE %in% names(prof$df), "Cluster_raw" %in% names(prof$df_all))

# Three frames, and only three. Every result below states which one it uses.
#   prof$df_all   N = 84  every participant with complete PSQI components
#   prof$df       N = 80  ... minus the excluded 4-member cluster
#   frame_model   N = 79  ... complete on SP_ANALYSIS_VARS
#
# SP_ANALYSIS_VARS is the single completeness rule behind N = 79: one participant
# has no age. Table S1, Table 2, the adjusted means and the simple effects are all
# built from it, which is what makes them all report df = 1, 73 (79 observations,
# 6 model parameters: intercept, age, sex, Profile, TMD, Profile x TMD).
#
# frame_corr is not a fourth rule: the eleven outcomes are complete for all 80, so
# it differs from frame_model only by the participant with missing age. The
# correlation structure is reported on it because no covariate enters a
# correlation, which is what the Figure 4 caption states (N = 80).
frame_corr  <- sp_complete(prof$df, SP_OUTCOMES_11)
frame_model <- sp_complete(prof$df, SP_ANALYSIS_VARS)
sp_log("frames: PSQI-complete %d | profiled %d | correlations %d | models %d",
       nrow(prof$df_all), nrow(prof$df), nrow(frame_corr), nrow(frame_model))


# ══════════════════════════════════════════════════════════════════════════════
# Section 1. Participants
# ══════════════════════════════════════════════════════════════════════════════
sp_log("Section 1 | Participants")

cascade <- data.frame(
  step  = 1:4,
  stage = c("enrolled",
            "complete PSQI components",
            "retained after excluding the small cluster",
            "complete on all analysis variables"),
  n = c(nrow(raw), nrow(prof$df_all), nrow(prof$df), nrow(frame_model)),
  n_excluded = c(NA_integer_,
                 nrow(raw) - nrow(prof$df_all),
                 nrow(prof$df_all) - nrow(prof$df),
                 nrow(prof$df) - nrow(frame_model)),
  reason = c(NA_character_,
             "incomplete PSQI components",
             sprintf("cluster of n <= %d, invariant on Habitual Sleep Efficiency", MIN_CLUSTER_N),
             "missing age"),
  stringsAsFactors = FALSE)
sp_write(cascade, paths, "01_sample_cascade.csv")

# Table 1. Age is missing for one TMD participant, so the age columns rest on
# n = 31 in the TMD group and N = 83 overall, while the sex counts use all 84;
# sp_describe_group() carries both as explicit _n / _missing columns.
table1 <- sp_describe_group(raw,
                            group_col    = SP_GROUP,
                            numeric_vars = SP_AGE,
                            count_vars   = SP_SEX,
                            group_levels = SP_GROUP_LEVELS)
sp_write(table1, paths, "01_table1_sample_characteristics.csv")

# Sex x TMD status on all 84 participants. Both variants are computed because the
# manuscript and the working notes disagree about which one was reported, and a
# recomputation is the only thing that can settle it: the uncorrected and the
# Yates-corrected chi-square are different tests of the same table.
sex_chisq <- rbind(sp_chisq(raw, SP_SEX, SP_GROUP, correct = FALSE),
                   sp_chisq(raw, SP_SEX, SP_GROUP, correct = TRUE))
sp_write(sex_chisq, paths, "01_sex_by_group_chisq.csv")
sp_log("  sex x TMD (N = %d): chi2 = %.2f, p = %s (uncorrected) | chi2 = %.2f, p = %s (Yates)",
       sex_chisq$n_obs[1], sex_chisq$chi2[1], fmt_p(sex_chisq$p[1]),
       sex_chisq$chi2[2], fmt_p(sex_chisq$p[2]))


# ══════════════════════════════════════════════════════════════════════════════
# Section 2. Stage 1a / 1b -- sleep-severity profiling
# ══════════════════════════════════════════════════════════════════════════════
sp_log("Section 2 | Sleep-severity profiles")

# The same canonical sp_pca() call the derivation makes internally, on the same
# frame, so the eigenvalues written here are by construction the ones the
# clustering used. Percentages are derived from the eigenvalues themselves, which
# is the quantity the Results quote (PC1 = 28.5%, PC2 = 23.9%, PC3 = 17.1%).
pca <- sp_pca(prof$df_all, names(SP_PSQI_COMPONENTS))
eigenvalues <- data.frame(
  Component        = seq_along(pca$eigenvalues),
  Eigenvalue       = pca$eigenvalues,
  Pct_variance     = 100 * pca$eigenvalues / sum(pca$eigenvalues),
  Cum_pct_variance = 100 * cumsum(pca$eigenvalues) / sum(pca$eigenvalues),
  Retained         = seq_along(pca$eigenvalues) <= pca$n_retained)
sp_write(eigenvalues, paths, "02_pca_eigenvalues.csv")
sp_log("  PCA: %d components retained (Kaiser), %.1f%% cumulative variance",
       pca$n_retained, eigenvalues$Cum_pct_variance[pca$n_retained])

# Loadings of the retained components only -- those are the ones the Results
# interpret and the ones the biplots draw.
retained_pcs <- seq_len(pca$n_retained)
loadings <- as.data.frame(pca$loadings[, retained_pcs, drop = FALSE])
names(loadings) <- paste0("PC", retained_pcs)
loadings <- data.frame(variable = rownames(pca$loadings),
                       label    = unname(SP_PSQI_COMPONENTS[rownames(pca$loadings)]),
                       loadings, row.names = NULL, check.names = FALSE)
sp_write(loadings, paths, "02_pca_loadings.csv")

# The clustering solution as a whole: the cut, its sizes, and which cluster left.
# "ward.D2" applied to Euclidean distances is Ward's method on squared Euclidean
# distances, which is how the Methods describe it.
cluster_ids <- as.integer(names(prof$sizes))
cluster_solution <- data.frame(
  cluster                = cluster_ids,
  n                      = as.integer(prof$sizes),
  status                 = ifelse(cluster_ids %in% prof$dropped, "excluded", "retained"),
  profile                = unname(prof$profile_map[as.character(cluster_ids)]),
  k                      = K_CLUSTERS,
  linkage                = "ward.D2",
  distance               = "euclidean",
  n_components_clustered = pca$n_retained,
  sizes                  = paste(as.integer(prof$sizes), collapse = ", "),
  n_retained_total       = nrow(prof$df),
  stringsAsFactors       = FALSE)
sp_write(cluster_solution, paths, "02_cluster_solution.csv")

profile_summary <- do.call(rbind, lapply(SP_PROFILE_LABELS, function(lv) {
  s <- prof$df[prof$df[[PROFILE]] == lv, ]
  data.frame(profile       = lv,
             n             = nrow(s),
             n_control     = sum(s[[SP_GROUP]] == SP_GROUP_LEVELS[1]),
             n_TMD         = sum(s[[SP_GROUP]] == SP_GROUP_LEVELS[2]),
             PSQI_total_M  = mean(s[[SP_PSQI_TOTAL]], na.rm = TRUE),
             PSQI_total_SD = sd(s[[SP_PSQI_TOTAL]],   na.rm = TRUE),
             stringsAsFactors = FALSE)
}))
row.names(profile_summary) <- NULL
sp_write(profile_summary, paths, "02_profile_summary.csv")
for (i in seq_len(nrow(profile_summary))) {
  sp_log("  %s: n = %d (%d TMD, %d control), PSQI total M = %.2f, SD = %.2f",
         profile_summary$profile[i], profile_summary$n[i], profile_summary$n_TMD[i],
         profile_summary$n_control[i], profile_summary$PSQI_total_M[i],
         profile_summary$PSQI_total_SD[i])
}

# Why the small cluster was excluded, and why C4 cannot be analyzed afterwards:
# both are the same fact, so they are one computation. All seven components are
# checked so that the file itself shows C4 is the only one that is invariant in
# the retained sample rather than asserting it.
retained_rows <- !prof$df_all$Cluster_raw %in% prof$dropped
invariance <- do.call(rbind, lapply(names(SP_PSQI_COMPONENTS),
                                    function(v) sp_invariance(prof$df_all, v, retained_rows)))
invariance$label <- unname(SP_PSQI_COMPONENTS[invariance$variable])
row.names(invariance) <- NULL
sp_write(invariance, paths, "02_c4_invariance.csv")


# ══════════════════════════════════════════════════════════════════════════════
# Section 3. Stage 1c -- PSQI characterization among the profiles
# ══════════════════════════════════════════════════════════════════════════════
sp_log("Section 3 | PSQI components by profile")

# Seven components plus the total score: eight tests, Bonferroni alpha = 0.05/8.
# The component with no variance in the retained sample is skipped by the same
# invariance rule used in Section 2, not by a second, separate condition.
psqi_dvs    <- c(names(SP_PSQI_COMPONENTS), SP_PSQI_TOTAL)
psqi_labels <- c(SP_PSQI_COMPONENTS, setNames("PSQI Total Score", SP_PSQI_TOTAL))
psqi_anovas <- sp_anova_battery(prof$df,
                                dvs       = psqi_dvs,
                                labels    = unname(psqi_labels[psqi_dvs]),
                                group_col = PROFILE,
                                alpha     = SP_ALPHA$psqi)
tested <- !is.na(psqi_anovas$p)
psqi_anovas$n_tested     <- sum(tested)
psqi_anovas$n_significant <- sum(psqi_anovas$p[tested] < SP_ALPHA$psqi)
sp_write(psqi_anovas, paths, "03_psqi_anovas.csv")
sp_log("  %d of %d tested comparisons significant at alpha = %.5f (%d skipped for zero variance)",
       psqi_anovas$n_significant[1], psqi_anovas$n_tested[1], SP_ALPHA$psqi, sum(!tested))


# ══════════════════════════════════════════════════════════════════════════════
# Section 4. Stage 2 -- diagnostic composition of the profiles
# ══════════════════════════════════════════════════════════════════════════════
sp_log("Section 4 | Diagnostic composition")

# Uncorrected: n = 80 with all expected cell counts above 5.
composition_test <- sp_chisq(prof$df, PROFILE, SP_GROUP, correct = FALSE)
cells <- table(prof$df[[PROFILE]], prof$df[[SP_GROUP]])
composition <- data.frame(
  profile   = rownames(cells),
  n_control = as.integer(cells[, SP_GROUP_LEVELS[1]]),
  n_TMD     = as.integer(cells[, SP_GROUP_LEVELS[2]]),
  n_total   = as.integer(rowSums(cells)),
  stringsAsFactors = FALSE)
composition$pct_TMD <- 100 * composition$n_TMD / composition$n_total
# The test statistics are constant across the rows on purpose: one file carries
# both the cell counts the Results quote and the test computed on them.
composition <- cbind(composition,
                     composition_test[rep(1L, nrow(composition)), , drop = FALSE],
                     row.names = NULL)
sp_write(composition, paths, "04_profile_composition_chisq.csv")
sp_log("  chi2(%d) = %.2f, p = %s, V = %.2f (N = %d)",
       composition_test$df, composition_test$chi2, fmt_p(composition_test$p),
       composition_test$cramers_V, composition_test$n_obs)


# ══════════════════════════════════════════════════════════════════════════════
# Section 5. Stage 3a -- the outcome set and its correlation structure
# ══════════════════════════════════════════════════════════════════════════════
sp_log("Section 5 | Correlation structure of the outcomes (N = %d)", nrow(frame_corr))

# The fourteen candidates and what happened to each of them. Three SCL-90-R
# subscales are severely zero-inflated and never enter any analysis; STAI-Trait
# enters the correlation matrix (that is where its exclusion is decided) but not
# the modeling.
outcome_set <- rbind(
  data.frame(variable = names(SP_SCL_SUBSCALES),     label = unname(SP_SCL_SUBSCALES),
             instrument = "SCL-90-R"),
  data.frame(variable = names(SP_SCL_ZERO_INFLATED), label = unname(SP_SCL_ZERO_INFLATED),
             instrument = "SCL-90-R"),
  data.frame(variable = names(SP_BVS_SUBSCALES),     label = unname(SP_BVS_SUBSCALES),
             instrument = "BVS"),
  data.frame(variable = PANAS_PA, label = unname(OUTCOME_LABELS[PANAS_PA]),
             instrument = "PANAS"),
  data.frame(variable = PANAS_NA, label = unname(OUTCOME_LABELS[PANAS_NA]),
             instrument = "PANAS"),
  data.frame(variable = STAI,     label = unname(OUTCOME_LABELS[STAI]),
             instrument = "STAI-Trait"),
  stringsAsFactors = FALSE)
outcome_set$in_correlation_matrix <- outcome_set$variable %in% OUTCOMES_11
outcome_set$in_modeling           <- outcome_set$variable %in% OUTCOMES_10
outcome_set$status <- ifelse(outcome_set$in_modeling, "analyzed", "excluded")
outcome_set$reason <- ifelse(
  outcome_set$variable %in% names(SP_SCL_ZERO_INFLATED),
  "severely zero-inflated; not carried into the correlation matrix or any model",
  ifelse(outcome_set$variable == STAI,
         "negative correlations with every distress measure and a positive correlation with Positive Affect; excluded before modeling",
         ""))
outcome_set$n_candidates <- nrow(outcome_set)
sp_write(outcome_set, paths, "05_outcome_set.csv")

X11 <- as.data.frame(frame_corr[, OUTCOMES_11])
colnames(X11) <- unname(OUTCOME_LABELS[OUTCOMES_11])
R11 <- cor(X11)

# The matrix itself, which is what the correlation figure draws. Three decimals
# is well past what the figure prints and past any tolerance the check applies.
sp_write(data.frame(outcome = rownames(R11), R11, row.names = NULL, check.names = FALSE),
         paths, "05_correlation_matrix_11.csv", digits = 3)

correlation_summary <- sp_corr_summary(R11)
correlation_summary$n_obs <- nrow(X11)
sp_write(correlation_summary, paths, "05_correlation_summary.csv")
sp_log("  mean |r| = %.2f, median |r| = %.2f, range %.2f to %.2f",
       correlation_summary$mean_abs_r, correlation_summary$median_abs_r,
       correlation_summary$min_r, correlation_summary$max_r)

scl_block <- unname(OUTCOME_LABELS[names(SP_SCL_SUBSCALES)])
bvs_block <- unname(OUTCOME_LABELS[names(SP_BVS_SUBSCALES)])
pa_label   <- unname(OUTCOME_LABELS[PANAS_PA])
na_label   <- unname(OUTCOME_LABELS[PANAS_NA])
stai_label <- unname(OUTCOME_LABELS[STAI])

correlation_blocks <- rbind(
  cbind(comparison = "SCL-90-R distress block (within)", sp_block_range(R11, scl_block)),
  cbind(comparison = "Negative Affect vs SCL block",     sp_block_range(R11, na_label,   scl_block)),
  cbind(comparison = "Body Vigilance vs SCL block",      sp_block_range(R11, bvs_block,  scl_block)),
  cbind(comparison = "Positive Affect vs SCL block",     sp_block_range(R11, pa_label,   scl_block)),
  cbind(comparison = "STAI-Trait vs SCL block",          sp_block_range(R11, stai_label, scl_block)))
correlation_blocks$n_obs <- nrow(X11)
sp_write(correlation_blocks, paths, "05_correlation_blocks.csv")

# The evidence for dropping STAI-Trait: its correlation with each of the other
# ten, together with its distribution. All ten correlations are written rather
# than the three the Results quote, so the sign pattern is visible in the file.
others   <- setdiff(colnames(R11), stai_label)
stai_raw <- X11[[stai_label]]
stai_exclusion <- data.frame(
  variable         = STAI,
  label            = stai_label,
  n_obs            = nrow(X11),
  compared_with    = others,
  r                = as.numeric(R11[stai_label, others]),
  n_negative       = sum(R11[stai_label, others] < 0),
  n_comparisons    = length(others),
  stai_mean        = mean(stai_raw),
  stai_sd          = sd(stai_raw),
  stai_min         = min(stai_raw),
  stai_max         = max(stai_raw),
  stai_n_unique    = length(unique(stai_raw)),
  row.names        = NULL,
  stringsAsFactors = FALSE)
sp_write(stai_exclusion, paths, "05_stai_exclusion.csv")
sp_log("  STAI-Trait: negative with %d of %d other outcomes; excluded, leaving %d",
       stai_exclusion$n_negative[1], stai_exclusion$n_comparisons[1], length(SP_OUTCOMES_10))


# ══════════════════════════════════════════════════════════════════════════════
# Section 6. Stage 3a -- ten outcomes: MANCOVA, factorability, dimensionality
# ══════════════════════════════════════════════════════════════════════════════
sp_log("Section 6 | Ten-outcome MANCOVA and dimensionality (N = %d)", nrow(frame_model))

X10 <- as.data.frame(frame_model[, OUTCOMES_10])
colnames(X10) <- unname(OUTCOME_LABELS[OUTCOMES_10])
R10 <- cor(X10)

# The ten outcomes entered as ten dependent variables, before any reduction.
mancova10 <- sp_mancova(frame_model, OUTCOMES_10, FACTORS, COVARIATES)
mancova10$n <- nrow(frame_model)
sp_write(mancova10, paths, "06_mancova10_multivariate.csv")

# Table S1: the univariate follow-ups. Type III sums of squares with SUM-TO-ZERO
# contrasts -- sp_ancova() sets contr.sum internally and restores the option on
# exit, and it is the only place in the pipeline where contrasts are set. This
# matters: under R's default treatment contrasts, Type III "main effects" are
# simple effects at the reference level of the other factor, and every main
# effect in this paper would be wrong.
tableS1 <- sp_ancova_battery(frame_model,
                             dvs        = OUTCOMES_10,
                             labels     = unname(OUTCOME_LABELS[OUTCOMES_10]),
                             factors    = FACTORS,
                             covariates = COVARIATES,
                             alpha      = SP_ALPHA$outcomes10)
sp_write(tableS1, paths, "06_tableS1_univariate.csv")

# Factorability of the ten.
kmo <- sp_kmo(R10)
kmo$n_obs <- nrow(X10)
sp_write(kmo, paths, "06_kmo.csv")
sp_log("  KMO (overall, ten outcomes) = %.2f", kmo$MSA[kmo$scope == "overall"])

# Table S2: parallel analysis. THE TRAP: psych::fa.parallel() returns the MEAN
# simulated eigenvalue in $pc.sim even when a quantile is requested, so a mean
# can end up printed under a "95th percentile" heading. sp_parallel() computes
# the true 95th percentile from the simulated eigenvalue matrix and returns the
# mean only in a column explicitly named Random_mean. The parallel analysis runs
# ONCE, here, seeded; the table and the scree figure both read this file, so they
# cannot disagree about the random reference.
parallel_analysis <- sp_parallel(X10, n_iter = SP_PA_ITER,
                                 probs = SP_PA_QUANTILE, seed = SP_SEED)
sp_write(parallel_analysis, paths, "06_tableS2_parallel.csv")
sp_log("  parallel analysis retains %d dimension(s): %.2f vs %.2f at the %gth percentile",
       sum(parallel_analysis$Retained), parallel_analysis$Observed[1],
       parallel_analysis$Random_q95[1], 100 * SP_PA_QUANTILE)

# Table S3: the one-factor maximum-likelihood solution, extracted for
# interpretation. The GSI is the external anchor and is therefore held OUT of the
# ten -- SP_OUTCOMES_10 does not contain it -- so that its correlation with the
# factor score is informative rather than circular.
efa <- sp_efa1(X10, fm = "ml", anchor = frame_model[[GSI]], seed = SP_SEED)
sp_write(efa$loadings, paths, "06_tableS3_loadings.csv")

# Two different "% of variance" appear in the paper and must never be conflated:
# the first COMPONENT accounts for 54.1% (parallel analysis, Table S2 and the
# Results), while the extracted ML FACTOR accounts for a smaller share (the note
# under Table S3). Both are written, under names that say which is which.
efa_summary <- data.frame(
  n_obs                  = efa$n_obs,
  n_vars                 = efa$n_vars,
  extraction             = "maximum likelihood",
  rotation               = "none",
  pa_iterations          = SP_PA_ITER,
  pa_quantile            = SP_PA_QUANTILE,
  n_dimensions_retained  = sum(parallel_analysis$Retained),
  eigenvalue_1           = parallel_analysis$Observed[1],
  random_q95_1           = parallel_analysis$Random_q95[1],
  pct_variance_1         = parallel_analysis$Pct_variance[1],
  eigenvalue_2           = parallel_analysis$Observed[2],
  random_q95_2           = parallel_analysis$Random_q95[2],
  pct_variance_2         = parallel_analysis$Pct_variance[2],
  ml_factor_pct_variance = efa$var_pct,
  anchor                 = GSI,
  r_factor_score_anchor  = efa$r_anchor,
  stringsAsFactors       = FALSE)
sp_write(efa_summary, paths, "06_efa_summary.csv")
sp_log("  first component %.1f%% of variance | ML factor %.1f%% | r(factor score, GSI) = %.2f",
       efa_summary$pct_variance_1, efa_summary$ml_factor_pct_variance,
       efa_summary$r_factor_score_anchor)


# ══════════════════════════════════════════════════════════════════════════════
# Section 7. Stage 3b -- composite domains and the four-domain MANCOVA
# ══════════════════════════════════════════════════════════════════════════════
sp_log("Section 7 | Composite-domain MANCOVA (N = %d)", nrow(frame_model))

# The general-distress dimension is the factor score from Section 6 -- the SAME
# extraction, not a second one -- so the dimension partialled out of the three
# secondary domains is exactly the dimension Table S3 describes.
frame_model$gdist <- efa$scores

# Each domain is analyzed on the scale that best normalizes the model residuals:
# no transformation, log(x + 0.5), or sqrt(x - min + 1), whichever maximizes the
# Shapiro-Wilk W of the residuals of the full model.
transform_choice <- do.call(rbind, lapply(COMPOSITES, function(v)
  sp_pick_transform(frame_model, v, factors = FACTORS, covariates = COVARIATES)))

# TWO COLUMNS PER DOMAIN, AND THE PAPER USES BOTH. This is the one place in the
# pipeline where the multivariate omnibus and its univariate follow-ups are not
# computed on identical columns, and the manuscript says so in as many words:
#
#   Results, Composite-domain MANCOVA:  "The two-way MANCOVA on the four
#     composite domains AS MEASURED (age and sex as covariates) revealed ..."
#   Table 2, Note:  "General Distress was tested without residualization; Body
#     Vigilance, Positive Affect and Negative Affect were tested with the
#     general-distress dimension partialled out."
#
# So the OMNIBUS asks whether the four domains, on their analysis scale and
# otherwise untouched, differ by profile and diagnosis; the FOLLOW-UPS then ask
# whether each secondary domain carries signal BEYOND the general-distress
# dimension it shares with the GSI. Partialling that dimension out of three of
# the four dependent variables before the omnibus would make the omnibus a test
# of something the paper never claims to have tested -- and, because Pillai's
# trace is computed on the whole DV set, the two runs do not agree numerically.
# Both are written out (see below) so the difference is inspectable rather than
# asserted; only the "as measured" rows are the ones the Results report.
#
#   <domain>_scaled   the chosen transform, nothing else       -> the MANCOVA
#   <domain>_model    ... plus residualization where it applies -> Table 2
# General Distress is the primary outcome and is never residualized, so its two
# columns are identical by construction.
transforms  <- sp_transforms()
scaled_cols <- setNames(paste0(COMPOSITES, "_scaled"), COMPOSITES)
model_cols  <- setNames(paste0(COMPOSITES, "_model"),  COMPOSITES)
for (v in COMPOSITES) {
  chosen <- transform_choice$transform[transform_choice$dv == v]
  y <- transforms[[chosen]]$f(frame_model[[v]])
  frame_model[[scaled_cols[[v]]]] <- y
  if (v %in% SP_COMPOSITES_RESID) y <- sp_residualize(y, frame_model$gdist)
  frame_model[[model_cols[[v]]]] <- y
}

composite_domains <- data.frame(
  domain    = COMPOSITES,
  label     = unname(SP_COMPOSITES),
  tested_as = ifelse(COMPOSITES %in% SP_COMPOSITES_RESID, "residualized", "raw"),
  residualized_on = ifelse(COMPOSITES %in% SP_COMPOSITES_RESID,
                           "general-distress ML factor score (ten outcomes)", ""),
  n = nrow(frame_model),
  stringsAsFactors = FALSE)
composite_domains <- cbind(
  composite_domains,
  transform_choice[match(composite_domains$domain, transform_choice$dv),
                   setdiff(names(transform_choice), "dv"), drop = FALSE])
row.names(composite_domains) <- NULL
sp_write(composite_domains, paths, "07_composite_domains.csv")
for (i in seq_len(nrow(composite_domains))) {
  sp_log("  %-28s transform = %-4s tested as %s",
         composite_domains$label[i], composite_domains$transform[i],
         composite_domains$tested_as[i])
}

# The omnibus the manuscript reports is the one on the domains AS MEASURED. The
# residualized version is computed and written beside it, flagged, rather than
# left out: it is what the univariate follow-ups of Table 2 decompose, so a
# reader comparing the two is entitled to see both. Only the row set marked
# reported = TRUE appears in the Results.
mancova4 <- rbind(
  cbind(model = "as measured", reported = TRUE,
        sp_mancova(frame_model, unname(scaled_cols), FACTORS, COVARIATES)),
  cbind(model = "GSI as measured + three residualized", reported = FALSE,
        sp_mancova(frame_model, unname(model_cols), FACTORS, COVARIATES)))
mancova4$n <- nrow(frame_model)
sp_write(mancova4, paths, "07_mancova4_multivariate.csv")
for (e in c(PROFILE, SP_GROUP, paste(FACTORS, collapse = ":"))) {
  r <- mancova4[mancova4$reported & mancova4$effect == e, ]
  sp_log("  %-22s Pillai = %.2f, F(%d, %d) = %.2f, p = %s",
         e, r$Pillai, r$num_df, r$den_df, r$approx_F, fmt_p(r$p))
}

table2 <- sp_ancova_battery(frame_model,
                            dvs        = unname(model_cols),
                            labels     = unname(SP_COMPOSITES[names(model_cols)]),
                            factors    = FACTORS,
                            covariates = COVARIATES,
                            alpha      = SP_ALPHA$composites)
sp_write(table2, paths, "07_table2_univariate.csv")


# ══════════════════════════════════════════════════════════════════════════════
# Section 8. Stage 3b -- the Profile x TMD interaction on general distress
# ══════════════════════════════════════════════════════════════════════════════
sp_log("Section 8 | General distress: adjusted means and simple effects")

# The same model Table 2 reports for General Distress, refitted here so that the
# adjusted means and the contrasts provably come from it (sp_ancova() again, so
# again with sum-to-zero contrasts).
gsi_model_col <- model_cols[[GSI]]
gsi_transform <- transforms[[transform_choice$transform[transform_choice$dv == GSI]]]
gsi_fit       <- sp_ancova(frame_model, gsi_model_col, FACTORS, COVARIATES)

# Cell means adjusted for age and sex, back-transformed to the GSI scale with the
# inverse that ships with the transform actually selected above -- not with a
# separately written back-transformation that could drift away from it.
# `counts` is the analysis frame itself, not a table(): sp_adjusted_means()
# tabulates the cell n from the design-factor COLUMNS, so that the n reported
# beside an adjusted mean is counted on exactly the rows the model was fitted on.
# A table() object arrives with columns Var1/Var2/Freq and no factor names at all.
gsi_means <- sp_adjusted_means(gsi_fit$model, FACTORS,
                               inv    = gsi_transform$inv,
                               counts = frame_model)
sp_write(gsi_means, paths, "08_gsi_adjusted_means.csv")

# Four planned contrasts, Bonferroni-corrected within that family: the profile
# effect within each diagnostic group, and the diagnostic effect within each
# profile. The orientations the Results quote are Severe - Mild-Moderate and
# TMD - control.
gsi_simple <- rbind(
  sp_simple_effects(gsi_fit$model, of = PROFILE,  within = SP_GROUP, n_tests = N_SIMPLE_EFFECTS),
  sp_simple_effects(gsi_fit$model, of = SP_GROUP, within = PROFILE,  n_tests = N_SIMPLE_EFFECTS))
gsi_simple$alpha   <- SP_ALPHA$composites
gsi_simple$n_tests <- N_SIMPLE_EFFECTS
sp_write(gsi_simple, paths, "08_gsi_simple_effects.csv")
for (i in seq_len(nrow(gsi_simple))) {
  sp_log("  %s at %s: t(%d) = %.2f, p = %s, pB = %s",
         gsi_simple$contrast[i], gsi_simple$at[i], round(gsi_simple$df[i]),
         gsi_simple$t_ratio[i], fmt_p(gsi_simple$p[i]), fmt_p(gsi_simple$p_bonferroni[i]))
}


# ══════════════════════════════════════════════════════════════════════════════
# Section 9. Limitations check -- pressure pain thresholds by profile
# ══════════════════════════════════════════════════════════════════════════════
sp_log("Section 9 | Pressure pain thresholds by profile")

# The only analysis in the paper on a frame other than N = 79: it uses the
# profiled sample (N = 80) restricted to participants with a threshold at that
# site, so each site has its own n, which is recorded per row.
#
# The question is whether the profiles differ in experimental pain sensitivity
# once age, sex and diagnosis are accounted for, so diagnosis enters as an
# adjustment here rather than as a crossed design factor: the model is additive,
# with Profile the single factor of interest.
ppt_by_profile <- do.call(rbind, lapply(names(SP_PPT_SITES), function(v) {
  frame_ppt <- sp_complete(prof$df, c(v, SP_AGE, SP_SEX, SP_GROUP))
  fit <- sp_ancova(frame_ppt, v, factors = PROFILE,
                   covariates = c(SP_AGE, SP_SEX, SP_GROUP))
  eff <- sp_effects(fit$anova, terms = PROFILE, labels = "Profile")
  cell_M  <- tapply(frame_ppt[[v]], frame_ppt[[PROFILE]], mean, na.rm = TRUE)
  cell_SD <- tapply(frame_ppt[[v]], frame_ppt[[PROFILE]], sd,   na.rm = TRUE)
  data.frame(site      = v,
             label     = unname(SP_PPT_SITES[v]),
             n         = nrow(frame_ppt),
             M_mild    = unname(cell_M[SP_PROFILE_LABELS[1]]),
             SD_mild   = unname(cell_SD[SP_PROFILE_LABELS[1]]),
             M_severe  = unname(cell_M[SP_PROFILE_LABELS[2]]),
             SD_severe = unname(cell_SD[SP_PROFILE_LABELS[2]]),
             F         = eff$F,
             df1       = eff$df1,
             df2       = eff$df2,
             p         = eff$p,
             eta2p     = eff$eta2p,
             row.names = NULL,
             stringsAsFactors = FALSE)
}))
sp_write(ppt_by_profile, paths, "09_ppt_by_profile.csv")
for (i in seq_len(nrow(ppt_by_profile))) {
  sp_log("  %s (n = %d): profile effect F(%d, %d) = %.2f, p = %s",
         ppt_by_profile$label[i], ppt_by_profile$n[i], ppt_by_profile$df1[i],
         ppt_by_profile$df2[i], ppt_by_profile$F[i], fmt_p(ppt_by_profile$p[i]))
}


sp_log("01_analysis.R complete | 27 CSV files written to %s", paths$outputs)
