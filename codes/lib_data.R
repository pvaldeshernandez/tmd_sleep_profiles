# =============================================================================
# lib_data.R — data layer for the Sleep_Phenotypes reproduction repo
#
# WHAT THIS DOES
#   Everything that touches the raw spreadsheet or knows a column name:
#     1. path resolution and discovery of the input workbook   (sp_paths, sp_data_file)
#     2. the column/variable constants — the single source of truth (SP_* block)
#     3. the PSQI -> PCA -> Ward sleep-severity profile derivation, returning the
#        prcomp object, the hclust object and the cluster assignments
#                                       (sp_pca, sp_ward_cut, sp_derive_profiles)
#     4. listwise complete-case helpers            (sp_require_cols, sp_complete)
#
#   Response-scale selection (sp_transforms, sp_pick_transform) is NOT here: it
#   belongs with the modelling path, in lib_stats.R. See the closing note.
#
#   THIS IS THE ONLY FILE IN THE REPO THAT KNOWS THE DATA PATH OR A COLUMN NAME.
#   Every other script refers to variables through the SP_* constants defined
#   here. If the spreadsheet is ever renamed or a column is relabeled, this file
#   is the only one that changes.
#
# WHAT IT READS
#   The single *.xlsx workbook in <repo root>/data/ (restricted human-subjects
#   data; gitignored, never copied out, never re-exported at the participant
#   level). Discovery is automatic; SP_DATA_FILE overrides it with an explicit
#   path (this is what run_all.sh --data PATH sets).
#
# WHAT IT WRITES
#   Nothing. This file is pure library code with zero side effects: it defines
#   constants and functions and returns values. It creates no file in outputs/
#   or figures/ and prints nothing except optional progress messages on stderr.
#   (sp_paths() does mkdir outputs/ and figures/ if they are absent — that is
#   directory creation for later steps, not output.)
#
# HOW TO RUN
#   Not run directly. Source it from every analysis script:
#       source(file.path(dirname(sys.frame(1)$ofile), "lib_data.R"))
#   or, more simply, from a script in codes/:
#       source("codes/lib_data.R")            # run from the repo root
#   Parse check:
#       module load R/4.5 && Rscript -e 'invisible(parse("codes/lib_data.R"))'
#
# CONVENTIONS
#   US English. Fractional numbers are printed with a leading zero (0.34, never
#   .34). Profile labels are stored with an ASCII hyphen ("Mild-Moderate"); the
#   en dash used in the manuscript is applied at write/render time, so CSVs stay
#   plain ASCII.
# =============================================================================

suppressWarnings(suppressMessages({
  library(readxl)
}))


# ── Accessors for the named-vector constant idiom ────────────────────────────
# Every variable-set constant below is a NAMED character vector whose NAMES are
# the spreadsheet column names and whose VALUES are the manuscript labels, e.g.
#   c(PSY_SCL_DEP = "Depression").
# These two accessors are how callers get one or the other, so that no script
# ever has to remember which side is which.

# sp_cols(x): the column names of a variable-set constant. Accepts a bare
# character vector of column names too, so a caller can always pass either.
sp_cols <- function(x) {
  if (!is.null(names(x)) && all(nzchar(names(x)))) names(x) else unname(as.character(x))
}

# sp_labels(x): named character vector mapping column -> display label. For a
# bare (unnamed) input the column name is its own label.
sp_labels <- function(x) {
  cols <- sp_cols(x)
  labs <- if (!is.null(names(x)) && all(nzchar(names(x)))) unname(as.character(x)) else cols
  stats::setNames(labs, cols)
}


# =============================================================================
# CONSTANTS — the single source of truth for variables and coding
# =============================================================================

# Global determinism seed. Defined here because sp_derive_profiles() defaults to
# it; any other library that needs a seed should source this file rather than
# declare a second copy (a second copy is a fork waiting to drift).
SP_SEED <- 2026

# ── Analysis parameters the Methods state explicitly ─────────────────────────
# Parallel analysis: "observed eigenvalues compared with the 95th percentile of
# eigenvalues from 1,000 random data sets of the same size" (Methods, Stage 3a).
# Both numbers live here so that Table S2, Figure 5 and the Results sentence are
# describing one run with one setting, not three coincidentally equal ones.
SP_PA_ITER     <- 1000L
SP_PA_QUANTILE <- 0.95

# The three Bonferroni-corrected thresholds, one per planned family. They are a
# property of the DESIGN (how many tests the family contains), so they are fixed
# here rather than recomputed at each call site — which is what keeps the alpha
# printed in a table note identical to the alpha that decided its asterisks.
#   psqi        eight one-way ANOVAs: seven PSQI components + the total (Stage 1c)
#   outcomes10  the ten individual psychological outcomes          (Table S1)
#   composites  the four composite domains, and the four planned
#               simple-effects contrasts decomposing the interaction (Table 2)
SP_ALPHA <- list(psqi       = 0.05 / 8,    # 0.00625
                 outcomes10 = 0.05 / 10,   # 0.005
                 composites = 0.05 / 4)    # 0.0125

# ── Sleep: the seven PSQI components and the total score ─────────────────────
# Labels follow the Methods: "C1—Subjective Sleep Quality" etc., written here
# with a plain space so the strings survive a CSV round trip unchanged.
SP_PSQI_COMPONENTS <- c(
  PSY_PSQI_C1 = "C1 Subjective Sleep Quality",
  PSY_PSQI_C2 = "C2 Sleep Latency",
  PSY_PSQI_C3 = "C3 Sleep Duration",
  PSY_PSQI_C4 = "C4 Habitual Sleep Efficiency",
  PSY_PSQI_C5 = "C5 Sleep Disturbances",
  PSY_PSQI_C6 = "C6 Use of Sleep Medication",
  PSY_PSQI_C7 = "C7 Daytime Dysfunction")

SP_PSQI_TOTAL <- "PSY_PSQI_global"   # 0-21 sum; the severity index that orders the profiles

# ── Psychological outcomes ───────────────────────────────────────────────────
SP_SCL_SUBSCALES <- c(
  PSY_SCL_SOM = "Somatization",
  PSY_SCL_OC  = "Obsessive-Compulsive",
  PSY_SCL_IS  = "Interpersonal Sensitivity",
  PSY_SCL_DEP = "Depression",
  PSY_SCL_ANX = "Anxiety",
  PSY_SCL_HOS = "Hostility")

# Never analyzed. Present ONLY so that 03_outcomes.R can write a complete
# manifest of the SCL-90-R subscales and state, on the record, which three were
# set aside as zero-inflated before any model was fitted. Do not add these to
# any analysis set.
SP_SCL_ZERO_INFLATED <- c(
  PSY_SCL_PHOB = "Phobic Anxiety",
  PSY_SCL_PAR  = "Paranoid Ideation",
  PSY_SCL_PSY  = "Psychoticism")

SP_BVS_SUBSCALES <- c(
  PSY_BVS_Awareness = "BVS Awareness",
  PSY_BVS_Vigilance = "BVS Vigilance")

SP_BVS_TOTAL <- c(PSY_BVS_Total  = "Body Vigilance (BVS Total)")
SP_PANAS_PA  <- c(PSY_PANAS_PA   = "PANAS Positive Affect")
SP_PANAS_NA  <- c(PSY_PANAS_NA   = "PANAS Negative Affect")
SP_STAI      <- c(PSY_STAI_total = "STAI Trait Anxiety")
SP_GSI       <- c(PSY_SCL_GSI    = "General Distress (GSI)")

# The eleven candidate outcomes entering the correlation structure (Methods 3a),
# and the ten that survive the STAI-Trait exclusion.
SP_OUTCOMES_11 <- c(SP_SCL_SUBSCALES, SP_BVS_SUBSCALES,
                    SP_PANAS_PA, SP_PANAS_NA, SP_STAI)
SP_OUTCOMES_10 <- SP_OUTCOMES_11[setdiff(sp_cols(SP_OUTCOMES_11), sp_cols(SP_STAI))]

# ── The four composite domains (Methods 3b, Table 2) ─────────────────────────
SP_COMPOSITES <- c(
  PSY_SCL_GSI   = "General Distress (GSI)",
  PSY_BVS_Total = "Body Vigilance (BVS Total)",
  PSY_PANAS_PA  = "Positive Affect (PANAS-PA)",
  PSY_PANAS_NA  = "Negative Affect (PANAS-NA)")

# GSI is the primary outcome and is tested as measured. The other three share
# the general-distress dimension, so each is tested for signal BEYOND it: the
# maximum-likelihood general-distress factor score is partialled out of each.
SP_COMPOSITES_RESID <- sp_cols(SP_COMPOSITES)[-1]   # BVS Total, PANAS-PA, PANAS-NA

# ── Design variables ─────────────────────────────────────────────────────────
SP_AGE   <- "DEMO_age"
SP_SEX   <- "Gender"
SP_GROUP <- "TMJD_status"

# GENDER IS CODED 1/2 IN THE SPREADSHEET AND **1 = FEMALE**. This is not the
# alphabetical guess. It was fixed against Table 1, where the TMD group is 75%
# female (24/32) and the control group 40.4% female (21/52). Reading it the
# other way inverts every sex-adjusted mean in the paper. sp_load_raw() asserts
# the raw codes are exactly {1, 2} so the mapping can never silently apply to a
# recoded column.
SP_SEX_LEVELS   <- c(`1` = "Female", `2` = "Male")
SP_GROUP_LEVELS <- c("control", "TMJD")

# ── Derived profile variables (created by sp_derive_profiles) ────────────────
SP_PROFILE       <- "Profile"      # ordered factor, levels = SP_PROFILE_LABELS
SP_PROFILE_RAW   <- "Cluster_raw"  # integer cluster id straight from cutree()
SP_PROFILE_LABELS <- c("Mild-Moderate", "Severe")   # ASCII hyphen; en dash at write time

# ── Pressure-pain thresholds (the one check on a different analytic frame) ───
SP_PPT_SITES <- c(
  PPT_mass_RL_avg = "Masseter",
  PPT_TMJ_RL_avg  = "TMJ")

# ── THE completeness rule that defines N = 79 ────────────────────────────────
# Table S1, Table 2, the adjusted means and the simple effects are ALL built
# from sp_complete(prof$df, SP_ANALYSIS_VARS). That is what makes all four
# report df = 1, 73: N = 79 minus 6 model parameters (intercept, age, sex,
# Profile, TMD, Profile x TMD). If any one of them used a different rule its
# residual df would diverge from the published table.
SP_ANALYSIS_VARS <- unique(c(sp_cols(SP_OUTCOMES_11), sp_cols(SP_COMPOSITES),
                             SP_AGE, SP_SEX, SP_GROUP))


# =============================================================================
# PATHS AND INPUT DISCOVERY
# =============================================================================

# sp_script_dir(): directory of the script currently executing, whether it was
# launched with Rscript (--file=) or pulled in with source() (the ofile of a
# calling frame). Returns NA_character_ if neither applies (e.g. an interactive
# console). This is what lets every script run correctly from any working
# directory without hardcoding a path.
sp_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", args, value = TRUE)
  if (length(fa)) {
    return(dirname(normalizePath(sub("^--file=", "", fa[1]), mustWork = FALSE)))
  }
  for (i in seq_len(sys.nframe())) {
    of <- tryCatch(get("ofile", envir = sys.frame(i), inherits = FALSE),
                   error = function(e) NULL)
    if (is.character(of) && length(of) == 1L && nzchar(of)) {
      return(dirname(normalizePath(of, mustWork = FALSE)))
    }
  }
  NA_character_
}

# sp_paths(): the repo's four folders, resolved once.
#   root  <- $SP_REPRO_ROOT if set (run_all.sh exports it), otherwise the parent
#            of the executing script's directory (codes/ -> repo root), otherwise
#            the working directory.
# Creates outputs/ and figures/ if they are missing (idempotent). data/ is NOT
# created: its absence is a meaningful, reportable condition (see sp_data_file).
sp_paths <- function(root = Sys.getenv("SP_REPRO_ROOT", unset = NA_character_)) {
  if (is.na(root) || !nzchar(root)) {
    sd <- sp_script_dir()
    root <- if (!is.na(sd)) dirname(sd) else getwd()
    # Fallback safety: if the working directory was codes/ itself, step up.
    if (basename(root) == "codes") root <- dirname(root)
  }
  root <- normalizePath(root, mustWork = FALSE)
  p <- list(root    = root,
            codes   = file.path(root, "codes"),
            data    = file.path(root, "data"),
            outputs = file.path(root, "outputs"),
            figures = file.path(root, "figures"))
  if (!dir.exists(p$codes)) {
    stop("cannot locate the repo: no codes/ directory under '", root, "'.\n",
         "Set SP_REPRO_ROOT to the repo root, or run scripts via codes/run_all.sh.",
         call. = FALSE)
  }
  dir.create(p$outputs, showWarnings = FALSE, recursive = TRUE)
  dir.create(p$figures, showWarnings = FALSE, recursive = TRUE)
  p
}

# sp_data_file(): resolve the single input workbook.
#
# This is where the empty-data/ failure lives. run_all.sh performs the same
# check as a preflight (exit 2 / exit 3), but the check is DUPLICATED here on
# purpose: a direct `Rscript codes/03_outcomes.R` must fail with the same
# actionable message, never with a bare read_excel() error about a missing file.
#
# $SP_DATA_FILE (set by run_all.sh --data PATH) overrides discovery entirely.
sp_data_file <- function(paths = sp_paths(), pattern = "\\.xlsx$") {
  override <- Sys.getenv("SP_DATA_FILE", unset = "")
  if (nzchar(override)) {
    if (!file.exists(override)) {
      stop("ERROR: the spreadsheet given by SP_DATA_FILE does not exist: ", override,
           call. = FALSE)
    }
    return(normalizePath(override, mustWork = TRUE))
  }
  msg_absent <- paste0(
    "ERROR: no input spreadsheet in ", paths$data, "/. This repo ships without ",
    "data (data/ is gitignored). Copy Master_Merged_By_ID_short.xlsx into ",
    paths$data, "/ and re-run.")
  if (!dir.exists(paths$data)) stop(msg_absent, call. = FALSE)
  f <- list.files(paths$data, pattern = pattern, full.names = TRUE)
  f <- f[!grepl("^~\\$", basename(f))]   # ignore Excel lock files (~$name.xlsx)
  if (length(f) == 0L) stop(msg_absent, call. = FALSE)
  if (length(f) > 1L) {
    stop("ERROR: more than one spreadsheet in ", paths$data, "/:\n  ",
         paste(basename(f), collapse = "\n  "),
         "\nLeave exactly one, or name the one to use with ",
         "run_all.sh --data PATH (which sets SP_DATA_FILE).", call. = FALSE)
  }
  normalizePath(f, mustWork = TRUE)
}

# sp_load_raw(): THE ONLY READER OF data/.
#
# Returns a base data.frame (not a tibble) so that every downstream `df[, v]`,
# `df[[v]]` and complete.cases() behaves with plain base-R semantics.
#
# Coding applied here, once:
#   * Gender -> factor with labels from SP_SEX_LEVELS (1 = Female, 2 = Male),
#     after asserting the raw codes really are {1, 2}.
#   * TMJD_status -> factor with levels SP_GROUP_LEVELS = c("control", "TMJD"),
#     so "control" is the reference level everywhere.
# Making these factors at load, rather than inside each model, is what keeps a
# script from silently building its own differently ordered factor.
sp_load_raw <- function(path = sp_data_file(), quiet = FALSE) {
  if (!file.exists(path)) {
    stop("ERROR: input spreadsheet not found: ", path, call. = FALSE)
  }
  raw <- as.data.frame(suppressMessages(readxl::read_excel(path)),
                       stringsAsFactors = FALSE)

  sp_require_cols(raw, c(SP_SEX, SP_GROUP), what = "the input spreadsheet")

  sex_codes <- sort(unique(stats::na.omit(raw[[SP_SEX]])))
  expected  <- as.numeric(names(SP_SEX_LEVELS))
  if (!identical(as.numeric(sex_codes), expected)) {
    stop("ERROR: column '", SP_SEX, "' holds codes {",
         paste(sex_codes, collapse = ", "), "} but SP_SEX_LEVELS assumes {",
         paste(expected, collapse = ", "), "} with 1 = Female.\n",
         "Refusing to guess: verify the coding before continuing.", call. = FALSE)
  }
  raw[[SP_SEX]] <- factor(as.integer(raw[[SP_SEX]]),
                          levels = as.integer(names(SP_SEX_LEVELS)),
                          labels = unname(SP_SEX_LEVELS))

  grp <- unique(stats::na.omit(as.character(raw[[SP_GROUP]])))
  if (!all(grp %in% SP_GROUP_LEVELS)) {
    stop("ERROR: column '", SP_GROUP, "' holds unexpected value(s): ",
         paste(setdiff(grp, SP_GROUP_LEVELS), collapse = ", "),
         " (expected only: ", paste(SP_GROUP_LEVELS, collapse = ", "), ").",
         call. = FALSE)
  }
  raw[[SP_GROUP]] <- factor(as.character(raw[[SP_GROUP]]), levels = SP_GROUP_LEVELS)

  if (!quiet) {
    message(sprintf("read %d rows x %d columns from %s",
                    nrow(raw), ncol(raw), basename(path)))
  }
  raw
}


# =============================================================================
# COMPLETE-CASE HELPERS
# =============================================================================

# sp_require_cols(): guard that every named column is present. Fails loudly with
# the missing names instead of letting R return NULL and produce a downstream
# error three functions away from the cause.
sp_require_cols <- function(df, vars, what = "the data frame") {
  vars <- sp_cols(vars)
  miss <- setdiff(unique(vars), names(df))
  if (length(miss)) {
    stop("ERROR: column(s) missing from ", what, ": ",
         paste(miss, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

# sp_complete(): CONCEPT — listwise completeness on a named variable set.
# One implementation replaces every inline complete.cases(df[, c(...)]), which
# is what guarantees that two analyses claiming the same N really used the same
# rule. Pass SP_ANALYSIS_VARS to get the analytic N = 79 frame.
sp_complete <- function(df, vars) {
  vars <- sp_cols(vars)
  sp_require_cols(df, vars)
  df[stats::complete.cases(df[, unique(vars), drop = FALSE]), , drop = FALSE]
}


# =============================================================================
# PROFILE DERIVATION: PSQI -> PCA -> WARD
# =============================================================================

# sp_pca(): CONCEPT — principal components of a named variable block, with
# Kaiser retention (eigenvalue > 1).
#
# scale = TRUE reproduces the Methods exactly: the components are z-scored, then
# decomposed. Implemented as prcomp() on the pre-scaled matrix with
# center = FALSE, scale. = FALSE, which is numerically identical to the
# reference implementation the published percentages came from.
# scale = FALSE centers only (covariance PCA) — offered for generality; the
# manuscript never uses it.
sp_pca <- function(df, vars, scale = TRUE) {
  vars <- sp_cols(vars)
  sp_require_cols(df, vars)
  X <- as.matrix(df[, vars, drop = FALSE])
  Z <- scale(X, center = TRUE, scale = scale)
  pca <- stats::prcomp(Z, center = FALSE, scale. = FALSE)
  eig <- pca$sdev^2
  pct <- 100 * eig / sum(eig)
  list(pca         = pca,
       eigenvalues = eig,
       pct_var     = pct,            # PERCENT of total variance, per component
       cum_pct     = cumsum(pct),
       n_retained  = sum(eig > 1),   # Kaiser criterion
       scores      = pca$x,
       loadings    = pca$rotation)
}

# sp_ward_cut(): CONCEPT — agglomerative hierarchical cut of any score matrix.
#
# The Methods say "Ward's method, squared Euclidean distance". In R that is
# hclust(dist(x), method = "ward.D2") on the ordinary Euclidean distance:
# ward.D2 squares the dissimilarities internally. Using "ward.D" on squared
# distances is a different (and wrong) criterion.
sp_ward_cut <- function(scores, k, method = "ward.D2") {
  hc <- stats::hclust(stats::dist(as.matrix(scores)), method = method)
  list(hc = hc, cluster = stats::cutree(hc, k = k))
}

# sp_derive_profiles(): THE SINGLE CANONICAL DERIVATION of the sleep-severity
# profiles. Every script that needs profiles calls this and only this.
#
# CONCEPT, in order:
#   1. keep participants complete on the component block                (N = 84)
#   2. z-score the components -> PCA -> keep eigenvalue > 1             (3 PCs)
#   3. Ward's clustering of the retained scores, cut at k               (k = 3)
#   4. drop clusters of min_cluster_n members or fewer                  (n = 4 out)
#   5. order the survivors by mean severity on severity_col and label them
#                                              (Mild-Moderate n = 59, Severe n = 21)
#
# ARGUMENT SEMANTICS THAT ARE EASY TO GET WRONG
#   min_cluster_n is an INCLUSIVE drop threshold: clusters with THIS MANY
#   MEMBERS OR FEWER are removed (size <= min_cluster_n). min_cluster_n = 4
#   therefore removes the four-member cluster, which is the published behavior.
#
# Nothing about the PSQI is hardcoded: the component set, the severity index, k
# and the drop threshold are all arguments, so a re-analysis on a different
# component set or a different cut uses the same function.
#
# RETURNS a list:
#   df           retained participants (N = 80), with SP_PROFILE_RAW (integer
#                cluster id) and SP_PROFILE (ordered factor, Mild-Moderate first)
#   df_all       every complete-case participant (N = 84), same two columns;
#                SP_PROFILE is NA for members of the dropped cluster
#   retained     logical vector over df_all rows: TRUE if kept. This is the
#                index sp_invariance() needs to ask what the dropped cluster
#                was distinctive for (PSQI C4).
#   cluster      integer assignments over df_all rows (= df_all[[SP_PROFILE_RAW]])
#   pca          the full sp_pca() list (its $pca element is the prcomp object)
#   hc           the hclust object
#   n_pc         number of components retained by the Kaiser criterion
#   sizes        table of raw cluster sizes at the k-cut
#   dropped      raw cluster id(s) removed for smallness
#   profile_map  named vector, raw cluster id -> profile label
#   var_exp      percent of variance per component (same units as pca$pct_var)
#   k, linkage, distance, min_cluster_n, component_cols, severity_col, seed
#                the settings actually used — these populate the provenance
#                columns of 02_cluster_solution.csv
sp_derive_profiles <- function(raw,
                               component_cols = SP_PSQI_COMPONENTS,
                               severity_col   = SP_PSQI_TOTAL,
                               k              = 3,
                               min_cluster_n  = 4,
                               labels         = SP_PROFILE_LABELS,
                               seed           = SP_SEED,
                               linkage        = "ward.D2",
                               quiet          = FALSE) {
  set.seed(seed)
  cols <- sp_cols(component_cols)
  sp_require_cols(raw, c(cols, severity_col))

  # 1. complete cases on the component block
  d_all <- sp_complete(raw, cols)

  # 2. PCA of the z-scored components, Kaiser retention
  pc   <- sp_pca(d_all, cols, scale = TRUE)
  n_pc <- pc$n_retained
  if (n_pc < 1L) stop("ERROR: no principal component had an eigenvalue > 1.", call. = FALSE)

  # 3. Ward's clustering of the retained component scores
  wc <- sp_ward_cut(pc$scores[, seq_len(n_pc), drop = FALSE], k = k, method = linkage)
  d_all[[SP_PROFILE_RAW]] <- as.integer(wc$cluster)

  # 4. drop clusters at or below the smallness threshold (inclusive)
  sizes   <- table(d_all[[SP_PROFILE_RAW]])
  dropped <- as.integer(names(sizes)[sizes <= min_cluster_n])
  retained <- !(d_all[[SP_PROFILE_RAW]] %in% dropped)
  keep <- d_all[retained, , drop = FALSE]

  surviving <- sort(unique(keep[[SP_PROFILE_RAW]]))
  if (length(surviving) != length(labels)) {
    stop("ERROR: ", length(surviving), " cluster(s) survived the drop rule but ",
         length(labels), " label(s) were supplied (", paste(labels, collapse = ", "),
         "). Check k and min_cluster_n.", call. = FALSE)
  }

  # 5. order the survivors by mean severity: lowest mean gets the first label
  means <- tapply(keep[[severity_col]], keep[[SP_PROFILE_RAW]], mean, na.rm = TRUE)
  profile_map <- stats::setNames(labels, names(sort(means)))
  as_profile <- function(ids) {
    factor(unname(profile_map[as.character(ids)]), levels = labels)
  }
  keep[[SP_PROFILE]]  <- as_profile(keep[[SP_PROFILE_RAW]])
  d_all[[SP_PROFILE]] <- as_profile(d_all[[SP_PROFILE_RAW]])   # NA for the dropped cluster

  if (!quiet) {
    message(sprintf(
      "profiles: N = %d complete on the components -> %d PC(s) (%.1f%% of variance) -> k = %d -> dropped cluster %s (n = %d) -> N = %d",
      nrow(d_all), n_pc, pc$cum_pct[n_pc], k,
      paste(dropped, collapse = ", "), sum(!retained), nrow(keep)))
    for (lb in labels) {
      idx <- keep[[SP_PROFILE]] == lb
      message(sprintf("  %-14s n = %2d, %s M = %.2f (SD = %.2f)",
                      lb, sum(idx), severity_col,
                      mean(keep[[severity_col]][idx], na.rm = TRUE),
                      stats::sd(keep[[severity_col]][idx], na.rm = TRUE)))
    }
  }

  list(df             = keep,
       df_all         = d_all,
       retained       = retained,
       cluster        = d_all[[SP_PROFILE_RAW]],
       pca            = pc,
       hc             = wc$hc,
       n_pc           = n_pc,
       sizes          = sizes,
       dropped        = dropped,
       profile_map    = profile_map,
       var_exp        = pc$pct_var,
       k              = k,
       linkage        = linkage,
       distance       = "euclidean",
       min_cluster_n  = min_cluster_n,
       component_cols = component_cols,
       severity_col   = severity_col,
       seed           = seed)
}


# =============================================================================
# TRANSFORM SELECTION — NOT HERE
# =============================================================================
# sp_transforms() and sp_pick_transform() are defined ONCE, in lib_stats.R, and
# are deliberately absent from this file.
#
# They belong with the modelling path rather than with the data layer, because
# the scale an outcome is analyzed on is chosen by maximizing the Shapiro-Wilk W
# of the residuals of the ANALYSIS MODEL. sp_pick_transform() therefore fits
# through sp_ancova() — the one function that sets sum-to-zero contrasts — so
# that the scale is selected for exactly the model that will later be reported.
# A copy here could not do that without lib_data.R depending on lib_stats.R, and
# two copies with different signatures is precisely the fork this note exists to
# prevent: an earlier draft of this repo carried one in each file, and because
# lib_stats.R is sourced last, the copy in this file was dead code that still
# looked authoritative.
#
# See lib_stats.R, SECTION 3 (RESPONSE SCALE: TRANSFORMS AND THEIR INVERSES).

# =============================================================================
# End of lib_data.R
# =============================================================================
