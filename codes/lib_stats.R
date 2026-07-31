# =============================================================================
# lib_stats.R — the statistical engine of the Sleep_Phenotypes reproduction repo
#
# WHAT THIS SCRIPT DOES
#   Defines every canonical statistical function used by the analysis steps:
#     * correlation structure  — off-diagonal summaries and block ranges
#     * factorability          — Kaiser-Meyer-Olkin (KMO)
#     * dimensionality         — parallel analysis with a CORRECT 95th percentile
#     * one-factor ML EFA      — with an externally held-out anchor variable
#     * residualization        — partial one variable out of another
#     * the single Type III / sum-to-zero modelling path — ANCOVA, MANCOVA,
#       transform selection, adjusted means, simple effects, ANOVA batteries
#
#   Every function returns a tidy data frame (or a list containing one), so the
#   analysis steps can hand results straight to the canonical CSV writer.
#
# WHAT IT READS   Nothing. It touches neither data/ nor outputs/.
# WHAT IT WRITES  Nothing. No files, no figures, no plots. It is a library:
#                 sourcing it must have no effect other than defining objects.
#
# HOW TO RUN
#   It is not run on its own. It is sourced, either through the umbrella library
#     source("codes/00_lib.R")            # preferred: constants + all modules
#   or directly, for interactive work:
#     module load R/4.5
#     Rscript -e 'source("codes/lib_stats.R")'
#   Verify that it parses with:
#     module load R/4.5 && Rscript -e 'invisible(parse("codes/lib_stats.R"))'
#
# WHAT IT EXPECTS FROM THE REST OF THE LIBRARY
#   Constants  SP_SEED, SP_PA_ITER, SP_PA_QUANTILE appear as default argument
#              values. R evaluates defaults lazily, at call time, so they need
#              only exist when a function is called, not when this file is
#              sourced -- which is why lib_stats.R can be sourced in any order.
#   Function   sp_stars(p, alpha) from the I/O module supplies the significance
#              markers of the ANOVA batteries. It is called, never re-defined
#              here, so a table and a figure that both use it cannot disagree.
#
# THREE THINGS THAT ARE EASY TO GET WRONG, AND ARE HANDLED ONCE, HERE
#   1. CONTRAST CODING. Type III sums of squares are only interpretable when the
#      factors are coded to sum to zero. Under R's default treatment contrasts,
#      car::Anova(type = 3) silently returns main effects that are simple
#      effects at the reference level -- numbers that look plausible and are
#      wrong. sp_ancova() and sp_mancova() are the ONLY places the contrasts
#      option is touched, and both restore the previous setting via on.exit(),
#      so no analysis script can forget to set it and none can leak it.
#   2. THE psych::fa.parallel QUANTILE TRAP. fa.parallel() returns the MEAN
#      simulated eigenvalue in $pc.sim even when quant = 0.95 is requested. The
#      Methods declare the 95th percentile. sp_parallel() computes the true
#      percentile from the retained per-iteration eigenvalues and hands back the
#      mean only under a column explicitly named Random_mean, so a mean can
#      never again be printed beneath a "95th percentile" heading. See the long
#      comment at sp_parallel() for the column layout of pa$values.
#   3. SEX CODING. Sex is stored as 1/2 in the source spreadsheet and 1 = FEMALE
#      (established by the 75% female TMD group of Table 1). This module never
#      re-codes or re-levels it: it expects the covariate to arrive already a
#      factor labelled Female/Male by the loader. sp_ancova() asserts that the
#      design factors are factors, so a numerically coded sex entering as a
#      covariate would be modelled as a 1-df linear term rather than as a group
#      -- which is why the loader, not this file, owns that conversion.
#
# CONVENTIONS
#   US English throughout. Any number printed by these functions is formatted
#   with a leading zero on the fractional part (0.005, never .005).
# =============================================================================


# --- Dependencies ------------------------------------------------------------
# Checked, not attached: every call below is namespace-qualified, so sourcing
# this file adds nothing to the search path.
local({
  needed  <- c("psych", "car", "emmeans")
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing))
    stop("lib_stats.R requires the following R package(s), which are not installed: ",
         paste(missing, collapse = ", "),
         "\nInstall them, or load the environment documented in README.md.",
         call. = FALSE)
})

# Sum-to-zero coding for unordered factors, polynomial for ordered ones. Defined
# once so the two functions that set the option cannot drift apart. See note 1
# in the header for why this matters.
SP_CONTRASTS <- c("contr.sum", "contr.poly")


# =============================================================================
# SECTION 0 — DESCRIPTIVES AND CONTINGENCY
# =============================================================================

# --- sp_describe_group -------------------------------------------------------
# CONCEPT: describe a sample, and each of its groups, on any mix of continuous
# and categorical variables. This is Table 1, but nothing about it is specific to
# Table 1: the grouping variable, the continuous variables and the categorical
# variables are all arguments.
#
# THE ONE THING THIS FUNCTION EXISTS TO GET RIGHT: the DENOMINATORS.
#   * A continuous variable is summarized over its OWN non-missing values, and
#     the count that produced the mean is carried in <var>_n with the number of
#     missing values in <var>_missing. This is what lets the Table 1 note say
#     "age statistics are based on n = 31 for the TMD group and N = 83 overall"
#     as a computed fact rather than a remembered one.
#   * A categorical count is a percentage of the GROUP SIZE, not of the number
#     of non-missing responses on that variable, because "24 of the 32 TMD
#     participants are female" is the quantity the table reports.
# Reporting one denominator where the other is meant is the classic Table 1
# error, so both are computed here, once, and both are written to the CSV.
#
# ARGUMENTS
#   group_col     the grouping column (a factor, or anything coercible)
#   numeric_vars  continuous variables; each yields _M, _SD, _n, _missing
#   count_vars    categorical variables; each level L yields <L>_n and <L>_pct,
#                 plus one <var>_missing
#   group_levels  the levels to report, in order. NULL takes the factor's own
#                 level order, which is the loader's order (control, TMJD).
#   total_label   the label of the whole-sample row, which always comes first
#
# Returns one row per group, the whole sample first:
#   group, n, <num>_M, <num>_SD, <num>_n, <num>_missing, <level>_n, <level>_pct,
#   <cat>_missing
sp_describe_group <- function(df, group_col, numeric_vars = character(0),
                              count_vars = character(0), group_levels = NULL,
                              total_label = "Total") {
  numeric_vars <- if (length(numeric_vars)) sp_cols(numeric_vars) else character(0)
  count_vars   <- if (length(count_vars))   sp_cols(count_vars)   else character(0)
  sp_require_cols(df, c(group_col, numeric_vars, count_vars))

  g <- df[[group_col]]
  if (is.null(group_levels)) {
    group_levels <- if (is.factor(g)) levels(g) else sort(unique(as.character(g)))
  }
  rows <- c(list(rep(TRUE, nrow(df))),
            lapply(group_levels, function(l) !is.na(g) & as.character(g) == l))
  names(rows) <- c(total_label, group_levels)

  describe_one <- function(keep) {
    out <- data.frame(n = sum(keep))
    for (v in numeric_vars) {
      x  <- suppressWarnings(as.numeric(df[[v]][keep]))
      ok <- !is.na(x)
      out[[paste0(v, "_M")]]       <- if (any(ok))      mean(x[ok])      else NA_real_
      out[[paste0(v, "_SD")]]      <- if (sum(ok) > 1L) stats::sd(x[ok]) else NA_real_
      out[[paste0(v, "_n")]]       <- sum(ok)
      out[[paste0(v, "_missing")]] <- sum(!ok)
    }
    for (v in count_vars) {
      x   <- df[[v]][keep]
      lev <- if (is.factor(df[[v]])) levels(df[[v]])
             else sort(unique(as.character(stats::na.omit(df[[v]]))))
      for (l in lev) {
        k <- sum(!is.na(x) & as.character(x) == l)
        out[[paste0(l, "_n")]]   <- k
        # Percentage OF THE GROUP, not of the non-missing responses. See above.
        out[[paste0(l, "_pct")]] <- if (sum(keep)) 100 * k / sum(keep) else NA_real_
      }
      out[[paste0(v, "_missing")]] <- sum(is.na(x))
    }
    out
  }

  data.frame(group = names(rows),
             do.call(rbind, lapply(rows, describe_one)),
             row.names = NULL, stringsAsFactors = FALSE)
}


# --- sp_chisq ----------------------------------------------------------------
# CONCEPT: is one categorical variable distributed independently of another?
# Pearson chi-square on the two-way table, with Cramer's V as the effect size.
# Used twice: Sex x TMD status on all 84 participants, and Profile x TMD status
# on the 80 retained.
#
# `correct` IS AN ARGUMENT AND HAS NO SILENT DEFAULT BEHAVIOR. R's chisq.test()
# applies Yates's continuity correction to 2x2 tables BY DEFAULT, which is a
# DIFFERENT TEST from the uncorrected Pearson chi-square and gives a visibly
# different statistic on tables this size. The manuscript reports the
# uncorrected test, so correct = FALSE is the default here — the opposite of
# R's — and the setting is written into the returned row so that a CSV always
# records which of the two tests produced the number.
#
# Cramer's V = sqrt(chi2 / (N * (min(nrow, ncol) - 1))). For a 2x2 table that is
# the absolute phi coefficient.
#
# The count column is named `n_obs`, NOT `N`: the figure scripts resolve a cell-
# count column with a case-insensitive "^n$", and a column called `N` would be
# picked up as the observed count of a contingency cell, silently plotting the
# sample size where the cell frequency belongs.
#
# Returns one row: row_variable, col_variable, n_obs, chi2, df, p, cramers_V,
#                  correct, min_expected
sp_chisq <- function(df, row_variable, col_variable, correct = FALSE) {
  sp_require_cols(df, c(row_variable, col_variable))
  ok  <- !is.na(df[[row_variable]]) & !is.na(df[[col_variable]])
  tab <- table(droplevels(as.factor(df[[row_variable]][ok])),
               droplevels(as.factor(df[[col_variable]][ok])))
  if (any(dim(tab) < 2L))
    stop("sp_chisq(): '", row_variable, "' x '", col_variable,
         "' is not a two-way table (dimensions ", paste(dim(tab), collapse = " x "), ").")

  # The expected-count warning is suppressed because $min_expected is returned:
  # the reader can judge the approximation from the number rather than from a
  # warning that a log file may or may not preserve.
  ts <- suppressWarnings(stats::chisq.test(tab, correct = correct))
  n  <- sum(tab)

  data.frame(row_variable = row_variable,
             col_variable = col_variable,
             n_obs        = as.integer(n),
             chi2         = as.numeric(ts$statistic),
             df           = as.integer(ts$parameter),
             p            = as.numeric(ts$p.value),
             cramers_V    = sqrt(as.numeric(ts$statistic) / (n * (min(dim(tab)) - 1L))),
             correct      = correct,
             min_expected = min(ts$expected),
             row.names = NULL, stringsAsFactors = FALSE)
}


# --- sp_invariance -----------------------------------------------------------
# CONCEPT: does a variable still vary once part of the sample is removed?
#
# This is the single computation behind two statements the paper makes, which
# are the same fact seen from two sides: the four-member cluster was excluded
# because it was distinctive ONLY on PSQI C4 (Habitual Sleep Efficiency), and C4
# could not be entered into the one-way ANOVA battery afterwards because, with
# that cluster gone, it has no variance left. Computing it once means the
# exclusion rationale and the untestable-component note cannot come apart.
#
# `retained` is a logical vector over the rows of `df` — TRUE for the rows that
# survive. The function is written around that index rather than around a
# cluster id, so it applies to any exclusion rule, not just this one.
#
# Returns one row per variable:
#   variable, n_retained, n_excluded, mean/sd/min/max within the retained rows,
#   n_nonzero_retained, n_nonzero_excluded, n_unique_retained,
#   invariant_in_retained (fewer than two distinct values -> untestable)
sp_invariance <- function(df, variable, retained) {
  x <- suppressWarnings(as.numeric(df[[variable]]))
  retained <- as.logical(retained)
  if (length(retained) != length(x))
    stop("sp_invariance(): `retained` must have one entry per row (",
         length(retained), " vs ", length(x), ").")
  keep <- x[retained]
  drop <- x[!retained]
  uk   <- unique(keep[!is.na(keep)])

  data.frame(
    variable              = variable,
    n_retained            = sum(!is.na(keep)),
    n_excluded            = sum(!is.na(drop)),
    mean_retained         = if (any(!is.na(keep))) mean(keep, na.rm = TRUE) else NA_real_,
    sd_retained           = if (sum(!is.na(keep)) > 1L) stats::sd(keep, na.rm = TRUE) else NA_real_,
    min_retained          = if (any(!is.na(keep))) min(keep, na.rm = TRUE) else NA_real_,
    max_retained          = if (any(!is.na(keep))) max(keep, na.rm = TRUE) else NA_real_,
    n_nonzero_retained    = sum(keep != 0, na.rm = TRUE),
    mean_excluded         = if (any(!is.na(drop))) mean(drop, na.rm = TRUE) else NA_real_,
    n_nonzero_excluded    = sum(drop != 0, na.rm = TRUE),
    n_unique_retained     = length(uk),
    invariant_in_retained = length(uk) < 2L,
    row.names = NULL, stringsAsFactors = FALSE)
}


# =============================================================================
# SECTION 1 — CORRELATION STRUCTURE
# =============================================================================

# --- sp_corr_summary ---------------------------------------------------------
# CONCEPT: how intercorrelated is a set of measures? Summarizes the off-diagonal
# of ANY correlation matrix -- the quantities the Results section quotes.
# Returns: data.frame(n_vars, mean_abs_r, median_abs_r, min_r, max_r).
# Note that mean_abs_r and median_abs_r are computed on |r| (magnitude, ignoring
# direction) while min_r and max_r are SIGNED, because the manuscript reports
# "mean |r| = 0.40 ... range -0.37 to 0.88".
sp_corr_summary <- function(R) {
  R <- as.matrix(R)
  if (nrow(R) != ncol(R)) stop("sp_corr_summary(): R must be a square correlation matrix.")
  off <- R[upper.tri(R)]
  data.frame(n_vars       = ncol(R),
             mean_abs_r   = mean(abs(off)),
             median_abs_r = stats::median(abs(off)),
             min_r        = min(off),
             max_r        = max(off))
}


# --- sp_block_range ----------------------------------------------------------
# CONCEPT: the range of correlations WITHIN one block of variables, or BETWEEN
# two blocks. Works for any partition of any correlation matrix. When a block is
# compared with itself the unit diagonal is dropped automatically, so a "within"
# range is never inflated to 1.00 by self-correlations.
# `rows` / `cols` are variable names (or indices) into R.
# Returns: data.frame(min_r, max_r, n_pairs).
sp_block_range <- function(R, rows, cols = NULL) {
  R    <- as.matrix(R)
  cols <- if (is.null(cols)) rows else cols
  sub  <- R[rows, cols, drop = FALSE]
  v    <- if (identical(rows, cols)) sub[upper.tri(sub)] else as.vector(sub)
  data.frame(min_r = min(v), max_r = max(v), n_pairs = length(v))
}


# --- sp_kmo ------------------------------------------------------------------
# CONCEPT: is a correlation matrix suitable for factoring? Kaiser-Meyer-Olkin
# measure of sampling adequacy, overall and per variable, against the
# conventional threshold KMO >= 0.60 declared in the Methods.
# Returns one long data frame: an "overall" row followed by one row per variable,
# so the whole result is a single tidy CSV.
sp_kmo <- function(R) {
  R  <- as.matrix(R)
  k  <- psych::KMO(R)
  rbind(
    data.frame(scope = "overall", n_vars = ncol(R), MSA = as.numeric(k$MSA)),
    data.frame(scope = names(k$MSAi), n_vars = ncol(R), MSA = as.numeric(k$MSAi))
  )
}


# =============================================================================
# SECTION 2 — DIMENSIONALITY
# =============================================================================

# --- sp_parallel -------------------------------------------------------------
# CONCEPT: how many dimensions does a set of measures support? Horn's parallel
# analysis -- each observed eigenvalue of the correlation matrix compared with
# the 95th percentile of eigenvalues from `n_iter` random data sets of the same
# size. This is the single, seeded run behind BOTH Table S2 and Figure 5; the
# two read the same CSV, so their reference eigenvalues cannot disagree.
#
# THE psych TRAP, NEUTRALIZED HERE AND NOWHERE ELSE
#   psych::fa.parallel() reports the MEAN simulated eigenvalue in $pc.sim even
#   when quant = 0.95 is supplied; the quantile is used internally only to decide
#   $ncomp. Printing $pc.sim under a "95th percentile" heading is therefore a
#   silent, plausible-looking error. We compute the percentile ourselves from
#   pa$values, the matrix of per-iteration eigenvalues, and expose the mean only
#   in the column literally named Random_mean.
#
# LAYOUT OF pa$values (verified against psych 2.6.5 source)
#   With fa = "both" and raw data (so resample = TRUE) it has 4 * p columns:
#     [    1 :   p]  "C1..Cp"       component eigenvalues of RESAMPLED data
#     [  p+1 : 2p]   "F1..Fp"       factor    eigenvalues of RESAMPLED data
#     [ 2p+1 : 3p]   "CSim1..CSimp" component eigenvalues of SIMULATED data
#     [ 3p+1 : 4p]   "Fsim1..Fsimp" factor    eigenvalues of SIMULATED data
#   The FIRST p columns are the reference block used here, matching the published
#   Table S2. They are addressed by their psych-assigned names "C1".."Cp" when
#   those are present and positionally otherwise, which is equivalent (psych
#   always names the first p columns C1..Cp) but survives a future column-order
#   change in the package.
#
# A SECOND TRAP: fa.parallel() DISTRIBUTES ITS ITERATIONS WITH mclapply()
#   getOption("mc.cores") defaults to 2, so on Linux the iterations are run in
#   forked child processes. Forked children do not inherit a reproducible random
#   stream from set.seed() in the parent, so the reference eigenvalues change
#   from run to run even with the seed fixed -- while the observed eigenvalues,
#   which involve no simulation, stay identical. Verified here: two runs of the
#   same seeded call returned first-component references of 1.75 and 1.84.
#   This is almost certainly why the published Table S2 (1.78) and the Figure 5
#   caption (1.76) disagree: two runs of the same seeded code, not two analyses.
#   Forcing mc.cores = 1 makes mclapply() fall back to plain lapply() in the
#   parent process, which set.seed() does control, so the whole function becomes
#   bit-reproducible. The option is restored on exit.
#
# WHY fa = "both" AND fm ARE FIXED RATHER THAN COSMETIC
#   Both determine how many random draws each iteration consumes and therefore
#   the entire random stream. Changing either changes the reference eigenvalues
#   for a given seed. They are arguments so a re-analysis can state its choice,
#   but the manuscript's numbers correspond to fa = "both", fm = "ml".
#
# Returns: data.frame(Component, Observed, Random_q95, Random_mean,
#                     Pct_variance, Retained)
#   Observed     — eigenvalues of the observed correlation matrix (components)
#   Random_q95   — the true `probs` quantile of the random reference block
#   Random_mean  — psych's $pc.sim, i.e. the MEAN of the simulated block; a
#                  diagnostic column, never the reported reference
#   Pct_variance — Observed / p * 100 (an eigenvalue's share of total variance)
#   Retained     — Observed > Random_q95, the decision printed in Table S2. It is
#                  derived from the two columns beside it, so the table's
#                  "Retained" flag can never contradict its own numbers.
#   attr(x, "n_retained") — sum(Retained), for convenience; attributes are
#                  dropped by write.csv, so the CSV contract is unaffected.
sp_parallel <- function(X, n_iter = SP_PA_ITER, probs = SP_PA_QUANTILE,
                        seed = SP_SEED, fm = "ml") {
  X <- as.data.frame(X)
  p <- ncol(X)

  # Serial execution, so that set.seed() below actually governs every iteration.
  # See "A SECOND TRAP" above -- without this the function is not reproducible.
  old_mc <- options(mc.cores = 1L)
  on.exit(options(old_mc), add = TRUE)

  set.seed(seed)
  pa <- psych::fa.parallel(X, fa = "both", fm = fm, n.iter = n_iter,
                           quant = probs, plot = FALSE)

  cn  <- colnames(pa$values)
  idx <- if (!is.null(cn) && all(paste0("C", seq_len(p)) %in% cn))
    match(paste0("C", seq_len(p)), cn) else seq_len(p)

  q <- apply(pa$values[, idx, drop = FALSE], 2, stats::quantile, probs = probs)

  out <- data.frame(
    Component    = seq_len(p),
    Observed     = as.numeric(pa$pc.values),
    Random_q95   = as.numeric(q),
    Random_mean  = as.numeric(pa$pc.sim),
    Pct_variance = as.numeric(pa$pc.values) / p * 100,
    Retained     = as.numeric(pa$pc.values) > as.numeric(q)
  )
  attr(out, "n_retained") <- sum(out$Retained)
  out
}


# --- sp_efa1 -----------------------------------------------------------------
# CONCEPT: extract the single leading dimension of a set of measures and check it
# against an EXTERNAL anchor. `anchor` must be HELD OUT of X -- correlating the
# factor score with a variable that helped produce it is circular, and the whole
# point of the anchor is that it did not.
#
# Returns a list:
#   loadings — data.frame(Outcome, Loading) sorted by SIGNED loading, descending.
#              Signed, not absolute: Table S3 places the one negatively loading
#              outcome (Positive Affect) last rather than in the middle.
#   scores   — regression factor scores, in the ROW ORDER OF X (not the sorted
#              loading order), so they can be used directly as a residualization
#              target for the same rows.
#   var_pct  — variance accounted for by the ML factor, as a percentage. This is
#              the factor solution's own figure and is NOT the same quantity as
#              the first PRINCIPAL COMPONENT's share of variance, which comes
#              from sp_parallel()$Pct_variance. Reporting one for the other is a
#              real hazard here because the two are close but different.
#   r_anchor — cor(scores, anchor); NA when no anchor is supplied.
#   n_obs, n_vars
sp_efa1 <- function(X, fm = "ml", anchor = NULL, seed = SP_SEED) {
  X <- as.data.frame(X)
  set.seed(seed)
  # rotate = "none" is meaningless for a single factor but is stated explicitly
  # so the call reads unambiguously; scores = "regression" gives the Thurstone
  # scores whose correlation with the held-out anchor the manuscript reports.
  f1 <- psych::fa(X, nfactors = 1, fm = fm, rotate = "none", scores = "regression")

  L <- unclass(f1$loadings)
  loadings <- data.frame(Outcome = rownames(L),
                         Loading = as.numeric(L[, 1]),
                         row.names = NULL)
  loadings <- loadings[order(-loadings$Loading), , drop = FALSE]
  rownames(loadings) <- NULL

  scores   <- as.numeric(f1$scores[, 1])
  r_anchor <- if (is.null(anchor)) NA_real_
              else stats::cor(scores, as.numeric(anchor), use = "complete.obs")

  list(loadings = loadings,
       scores   = scores,
       var_pct  = as.numeric(f1$Vaccounted["Proportion Var", 1]) * 100,
       r_anchor = r_anchor,
       n_obs    = nrow(X),
       n_vars   = ncol(X))
}


# --- sp_residualize ----------------------------------------------------------
# CONCEPT: partial one variable out of another. Returns the part of `y` that is
# linearly unrelated to `on` -- what "tested with the general-distress dimension
# partialled out" means operationally.
# Length- and NA-preserving: the result is the same length as `y`, with NA
# wherever either input is missing, so it can be assigned straight back into a
# data frame column without silently shortening it.
sp_residualize <- function(y, on) {
  y  <- as.numeric(y)
  on <- as.numeric(on)
  if (length(y) != length(on))
    stop("sp_residualize(): y and on must have the same length (",
         length(y), " vs ", length(on), ").")
  ok  <- stats::complete.cases(y, on)
  out <- rep(NA_real_, length(y))
  out[ok] <- stats::residuals(stats::lm(y[ok] ~ on[ok]))
  out
}


# =============================================================================
# SECTION 3 — RESPONSE SCALE: TRANSFORMS AND THEIR INVERSES
# =============================================================================

# --- sp_transforms -----------------------------------------------------------
# CONCEPT: a candidate response scale is a transform AND its inverse, shipped
# together. Keeping them in one object is what guarantees that a figure's
# back-transform matches the transform the model was actually fitted on -- the
# defect that separate, hand-written back-transform helpers invite.
#
# Each entry is a list of four elements:
#   label  — human-readable description, for tables and logs
#   origin — function(x) giving the data-dependent offset the transform needs
#            (0 for the offset-free transforms). The square-root transform is
#            defined relative to the minimum of the data, so its inverse cannot
#            be a pure function of y alone; carrying the origin explicitly is
#            what makes the round trip exact instead of approximately right.
#   f      — function(x, origin) forward transform
#   inv    — function(y, origin) exact inverse of f
#
# Usage, e.g. to back-transform adjusted means onto the response scale:
#   tr  <- sp_transforms()[[sel$transform]]
#   org <- sel$origin                       # from sp_pick_transform()
#   sp_adjusted_means(fit, factors, inv = function(y) tr$inv(y, org))
sp_transforms <- function() {
  list(
    none = list(
      label  = "none",
      origin = function(x) 0,
      f      = function(x, origin = 0) x,
      inv    = function(y, origin = 0) y
    ),
    log = list(
      label  = "log(x + 0.5)",
      # The 0.5 offset keeps zeros finite; these are bounded symptom scales on
      # which exact zeros are common.
      origin = function(x) 0,
      f      = function(x, origin = 0) log(x + 0.5),
      inv    = function(y, origin = 0) exp(y) - 0.5
    ),
    sqrt = list(
      label  = "sqrt(x - min(x) + 1)",
      origin = function(x) min(x, na.rm = TRUE),
      # The forward transform can recover its own origin from the data it is
      # given, so a one-argument call is exact. The INVERSE cannot: y no longer
      # carries the shift. It therefore refuses to guess and names the fix,
      # rather than returning a plausible number on the wrong scale.
      f      = function(x, origin = min(x, na.rm = TRUE)) sqrt(x - origin + 1),
      inv    = function(y, origin) {
        if (missing(origin))
          stop("the square-root back-transform needs the `origin` recorded by ",
               "sp_pick_transform() (column `origin` of 07_composite_domains.csv).",
               call. = FALSE)
        y^2 - 1 + origin
      }
    )
  )
}


# --- sp_pick_transform -------------------------------------------------------
# CONCEPT: analyze each outcome on the scale that best normalizes ITS OWN MODEL
# RESIDUALS -- not the raw distribution. The candidate scales are compared by the
# Shapiro-Wilk statistic W of the residuals of the SAME model that will later be
# reported, which is why this function fits through sp_ancova() rather than
# building its own lm(): the selection cannot be made on a different model than
# the one it is selecting for.
#
# Ties and ordering: candidates are evaluated in the order given by
# names(candidates) and a later candidate must STRICTLY exceed the incumbent W to
# displace it. With the default order (none, log, sqrt) this makes the choice
# deterministic and reproduces the published selection exactly.
#
# Returns a one-row data.frame:
#   dv, transform (the chosen name), origin (the offset that transform needs, so
#   the inverse can be rebuilt from the CSV alone), W_<name> for each candidate,
#   and W_best. A candidate that cannot be evaluated -- e.g. log of a value at or
#   below -0.5 -- yields W = NA and is simply never selected.
sp_pick_transform <- function(df, dv, factors, covariates,
                              candidates = sp_transforms()) {
  x  <- as.numeric(df[[dv]])
  Ws <- stats::setNames(rep(NA_real_, length(candidates)), names(candidates))

  best <- NA_character_; bestW <- -Inf; best_origin <- NA_real_
  for (nm in names(candidates)) {
    tr  <- candidates[[nm]]
    org <- tr$origin(x)
    y   <- suppressWarnings(tr$f(x, org))
    # A candidate that puts any observation out of its domain -- log of a value
    # at or below -0.5, say -- is rejected outright rather than being scored on
    # the silently reduced set of rows that lm() would be left with.
    W <- if (!all(is.finite(y[!is.na(x)]))) NA_real_ else tryCatch({
      tmp <- df
      tmp[[".sp_y"]] <- y
      m <- sp_ancova(tmp, ".sp_y", factors, covariates)$model
      as.numeric(stats::shapiro.test(stats::residuals(m))$statistic)
    }, error = function(e) NA_real_)
    Ws[nm] <- W
    if (!is.na(W) && W > bestW) { bestW <- W; best <- nm; best_origin <- org }
  }
  if (is.na(best))
    stop("sp_pick_transform(): no candidate scale could be evaluated for '", dv, "'.")

  out <- data.frame(dv = dv, transform = best, origin = best_origin)
  for (nm in names(candidates)) out[[paste0("W_", nm)]] <- unname(Ws[nm])
  out$W_best <- bestW
  out
}


# =============================================================================
# SECTION 4 — THE SINGLE TYPE III / SUM-TO-ZERO MODELLING PATH
# =============================================================================

# --- .sp_check_names (internal) ----------------------------------------------
# Model formulae here are assembled from column names. Guard against a name that
# would need quoting, which would silently break term lookup in the ANOVA table.
.sp_check_names <- function(vars, what) {
  bad <- vars[vars != make.names(vars)]
  if (length(bad))
    stop("lib_stats.R: ", what, " must be syntactically valid R names; offending: ",
         paste(bad, collapse = ", "), call. = FALSE)
  invisible(TRUE)
}


# --- .sp_rhs (internal) ------------------------------------------------------
# Right-hand side shared by every model in the paper: covariates entered
# additively, design factors fully crossed.
.sp_rhs <- function(factors, covariates) {
  paste(c(covariates, paste(factors, collapse = " * ")), collapse = " + ")
}


# --- .sp_terms (internal) ----------------------------------------------------
# The ANOVA-table row names for the design effects, in reporting order:
# each factor's main effect, then their interaction.
.sp_terms <- function(factors) {
  if (length(factors) < 2) return(factors)
  c(factors, paste(factors, collapse = ":"))
}


# --- sp_ancova ---------------------------------------------------------------
# CONCEPT: one analysis of covariance, fitted the one correct way.
#
# THIS IS THE ONLY PLACE, TOGETHER WITH sp_mancova(), WHERE THE CONTRASTS OPTION
# IS SET. Type III sums of squares partition variance in a way that only has the
# intended meaning when factors are coded to sum to zero. Under R's default
# treatment contrasts, car::Anova(type = 3) reports each main effect as a simple
# effect at the other factor's reference level -- numbers that are wrong without
# looking wrong. Setting the option here, and restoring it on exit, means no
# analysis script can forget it and none can leave it set for unrelated code.
#
# Sex enters through `covariates`. It must already be a FACTOR (1 = Female; see
# the header). A numerically coded sex would be fitted as a linear term instead
# of a group contrast, which no assertion below can detect, so the loader owns
# that conversion and this function only asserts the design factors.
#
# Returns: list(model = the fitted lm, anova = the car::Anova table).
sp_ancova <- function(df, dv, factors, covariates, type = 3) {
  .sp_check_names(c(dv, factors, covariates), "model variables")
  miss <- setdiff(c(dv, factors, covariates), names(df))
  if (length(miss))
    stop("sp_ancova(): column(s) not found in the data: ", paste(miss, collapse = ", "))
  not_factor <- factors[!vapply(df[factors], is.factor, logical(1))]
  if (length(not_factor))
    stop("sp_ancova(): design factor(s) must be factors, not numeric: ",
         paste(not_factor, collapse = ", "),
         "\n(Type III sums of squares would otherwise be meaningless.)")

  old <- options(contrasts = SP_CONTRASTS)   # sum-to-zero; see the note above
  on.exit(options(old), add = TRUE)          # restored even if the fit errors

  fml <- stats::as.formula(paste(dv, "~", .sp_rhs(factors, covariates)))
  m   <- stats::lm(fml, data = df)
  list(model = m, anova = car::Anova(m, type = type))
}


# --- sp_effects --------------------------------------------------------------
# CONCEPT: pull the reported quantities for named terms out of ANY Type III
# table. One implementation of partial eta squared for the whole repository.
#   eta2p = SS_term / (SS_term + SS_residual)
# `terms`  — row names in the ANOVA table (e.g. "Cluster:TMJD_status")
# `labels` — how those terms are reported (e.g. "Interaction"); they become the
#            `term` column, so the output is already in the paper's vocabulary.
# Returns: data.frame(term, F, df1, df2, p, eta2p).
sp_effects <- function(anova_tab, terms, labels = terms) {
  a <- as.data.frame(anova_tab)
  if (length(labels) != length(terms))
    stop("sp_effects(): `labels` must be the same length as `terms`.")
  miss <- setdiff(c(terms, "Residuals"), rownames(a))
  if (length(miss))
    stop("sp_effects(): term(s) absent from the ANOVA table: ", paste(miss, collapse = ", "))

  sse <- a["Residuals", "Sum Sq"]
  dfe <- a["Residuals", "Df"]
  data.frame(term  = labels,
             F     = a[terms, "F value"],
             df1   = a[terms, "Df"],
             df2   = dfe,
             p     = a[terms, "Pr(>F)"],
             eta2p = a[terms, "Sum Sq"] / (a[terms, "Sum Sq"] + sse),
             row.names = NULL)
}


# --- sp_ancova_battery -------------------------------------------------------
# CONCEPT: the same ANCOVA applied across a set of outcomes, reported wide --
# one row per outcome, three effects across the columns. Called exactly twice in
# the pipeline (the ten individual outcomes of Table S1, the four composite
# domains of Table 2), so both tables come from one implementation and their
# residual degrees of freedom cannot diverge.
#
# ORDER OF OPERATIONS PER OUTCOME (this order is the published one):
#   1. transform  — if `transform_map` names this outcome
#   2. residualize — if `residualize_on` names this outcome
#   3. fit and extract, through sp_ancova() and sp_effects()
#
# ARGUMENTS
#   dvs, labels    — outcome columns and their display names, same length.
#   factors        — the two design factors, crossed.
#   covariates     — additive covariates (age and sex here).
#   alpha          — Bonferroni-corrected threshold for this family; it is both
#                    recorded as a column and used to mark the `sig_*` columns.
#   transform_map  — named character vector, outcome -> transform name, e.g.
#                      c(PSY_SCL_GSI = "log", PSY_PANAS_PA = "none")
#                    Outcomes absent from it are analyzed untransformed.
#   residualize_on — named list, outcome -> the variable to partial out, given
#                    either as a length-1 column name in `df` or as a numeric
#                    vector of nrow(df), e.g.
#                      setNames(as.list(rep("gdist", 3)), SP_COMPOSITES_RESID)
#                    Outcomes absent from it are analyzed as measured.
#   effect_labels  — display names of the three effects; the default is this
#                    paper's vocabulary and fixes the output column names.
#
# Returns one row per outcome with columns:
#   dv, label, n, df1, df2,
#   F_<eff>, p_<eff>, eta2p_<eff>, sig_<eff>   for each effect label,
#   alpha, transform, tested_as, residualized_on
# `df1` is the shared numerator df (all design effects have 1 df in this design);
# it is NA if the effects ever disagree, rather than quietly reporting the first.
sp_ancova_battery <- function(df, dvs, labels, factors, covariates, alpha,
                              transform_map = NULL, residualize_on = NULL,
                              effect_labels = c("Profile", "TMD", "Interaction")) {
  if (!exists("sp_stars", mode = "function"))
    stop("sp_ancova_battery(): sp_stars() not found. Source the I/O module ",
         "(codes/00_lib.R) so tables and figures share one significance rule.")
  if (length(labels) != length(dvs))
    stop("sp_ancova_battery(): `labels` must be the same length as `dvs`.")
  terms <- .sp_terms(factors)
  if (length(effect_labels) != length(terms))
    stop("sp_ancova_battery(): `effect_labels` must have one entry per design effect (",
         length(terms), ").")
  cand <- sp_transforms()

  rows <- lapply(seq_along(dvs), function(i) {
    v <- dvs[i]
    d <- df
    x <- as.numeric(d[[v]])

    # 1. response scale
    tname <- if (!is.null(transform_map) && v %in% names(transform_map))
      as.character(transform_map[[v]]) else "none"
    if (!tname %in% names(cand))
      stop("sp_ancova_battery(): unknown transform '", tname, "' requested for ", v, ".")
    tr <- cand[[tname]]
    y  <- tr$f(x, tr$origin(x))

    # 2. partial out the shared dimension, where the design calls for it
    on_name <- NA_character_; tested_as <- "raw"
    if (!is.null(residualize_on) && v %in% names(residualize_on)) {
      on <- residualize_on[[v]]
      if (is.character(on) && length(on) == 1L) {
        if (!on %in% names(d))
          stop("sp_ancova_battery(): residualization target '", on, "' is not a column of the data.")
        on_name <- on; on <- as.numeric(d[[on]])
      } else {
        on_name <- "supplied vector"; on <- as.numeric(on)
      }
      y <- sp_residualize(y, on)
      tested_as <- "residualized"
    }

    # 3. fit and extract
    d[[".sp_y"]] <- y
    fit <- sp_ancova(d, ".sp_y", factors, covariates)
    eff <- sp_effects(fit$anova, terms, effect_labels)

    out <- data.frame(dv = v, label = labels[i],
                      n   = stats::nobs(fit$model),
                      df1 = if (length(unique(eff$df1)) == 1L) eff$df1[1] else NA_integer_,
                      df2 = eff$df2[1],
                      stringsAsFactors = FALSE)
    for (j in seq_len(nrow(eff))) {
      lab <- eff$term[j]
      out[[paste0("F_",     lab)]] <- eff$F[j]
      out[[paste0("p_",     lab)]] <- eff$p[j]
      out[[paste0("eta2p_", lab)]] <- eff$eta2p[j]
      out[[paste0("sig_",   lab)]] <- sp_stars(eff$p[j], alpha)
    }
    out$alpha           <- alpha
    out$transform       <- tname
    out$tested_as       <- tested_as
    out$residualized_on <- on_name
    out
  })
  do.call(rbind, rows)
}


# --- .sp_pillai (internal) ---------------------------------------------------
# Pillai's trace and its F approximation from a pair of SSP matrices.
#
#   V = tr(H (H + E)^-1) = sum of the s largest eigenvalues of H (H + E)^-1
#
# with s = min(p, df_h), m = (|p - df_h| - 1)/2, n = (df_e - p - 1)/2, and
#
#   F = ((2n + s + 1) / (2m + s + 1)) * V / (s - V)
#
# on s(2m + s + 1) and s(2n + s + 1) degrees of freedom. This is the standard
# approximation (Muller & Peterson, 1984) -- the same one stats:::Pillai and SPSS
# use -- written out here so the multivariate test does not depend on parsing
# another package's printed table.
.sp_pillai <- function(H, E, df_h, df_e, p) {
  ev  <- Re(eigen(qr.solve(H + E, H), only.values = TRUE)$values)
  s   <- min(p, df_h)
  V   <- sum(sort(ev, decreasing = TRUE)[seq_len(s)])
  m   <- 0.5 * (abs(p - df_h) - 1)
  n   <- 0.5 * (df_e - p - 1)
  df1 <- s * (2 * m + s + 1)
  df2 <- s * (2 * n + s + 1)
  Fv  <- (df2 / df1) * (V / (s - V))
  list(V = V, F = Fv, df1 = df1, df2 = df2,
       p = stats::pf(Fv, df1, df2, lower.tail = FALSE))
}


# --- sp_mancova --------------------------------------------------------------
# CONCEPT: the multivariate omnibus for any set of dependent variables, by
# Pillai's trace. Called twice (the ten outcomes, the four composite domains).
#
# TYPE III, NOT SEQUENTIAL -- and this matters. summary.manova() gives Type I
# (sequential) sums of squares, under which each term is tested against only the
# terms entered before it, so the "main effects" depend on formula order. The
# Methods declare Type III sums of squares with sum-to-zero contrasts, so this
# function does what the Methods say: car::Manova(type = 3) on an lm fitted under
# contr.sum. The contrasts are not cosmetic here -- under treatment contrasts a
# Type III "main effect" is the simple effect at the reference level, which is a
# different hypothesis. Both requirements are enforced below.
#
# ALL effects are returned, covariates included, because the manuscript reports
# the sex and age covariates' multivariate tests alongside the design effects.
# The Type III intercept row is dropped; it tests nothing the paper reports.
# Returns: data.frame(effect, Pillai, approx_F, num_df, den_df, p, n).
sp_mancova <- function(df, dvs, factors, covariates, type = 3) {
  .sp_check_names(c(dvs, factors, covariates), "model variables")
  miss <- setdiff(c(dvs, factors, covariates), names(df))
  if (length(miss))
    stop("sp_mancova(): column(s) not found in the data: ", paste(miss, collapse = ", "))
  not_factor <- factors[!vapply(df[factors], is.factor, logical(1))]
  if (length(not_factor))
    stop("sp_mancova(): design factor(s) must be factors, not numeric: ",
         paste(not_factor, collapse = ", "),
         "\n(Type III sums of squares would otherwise be meaningless.)")

  old <- options(contrasts = SP_CONTRASTS)   # required for Type III; see above
  on.exit(options(old), add = TRUE)          # restored even if the fit errors

  Y   <- as.matrix(df[, dvs, drop = FALSE])
  fml <- stats::as.formula(paste("Y ~", .sp_rhs(factors, covariates)))
  environment(fml) <- environment()          # so the formula can see Y
  a   <- car::Manova(stats::lm(fml, data = df), type = type)

  eff  <- setdiff(names(a$SSP), "(Intercept)")
  rows <- lapply(eff, function(t) {
    st <- .sp_pillai(a$SSP[[t]], a$SSPE, a$df[[t]], a$error.df, ncol(Y))
    data.frame(effect = t, Pillai = st$V, approx_F = st$F,
               num_df = st$df1, den_df = st$df2, p = st$p, n = nrow(df))
  })
  do.call(rbind, c(rows, list(make.row.names = FALSE)))
}


# --- sp_adjusted_means -------------------------------------------------------
# CONCEPT: cell means adjusted for the covariates, optionally returned on the
# response scale. emmeans holds numeric covariates at their mean and averages
# equally over the levels of factor covariates -- which is what "adjusted for age
# and sex" means here.
#
# `inv`    — a UNARY back-transform, normally built from the transform that was
#            actually selected:  function(y) tr$inv(y, origin).  When NULL the
#            model scale is passed through unchanged.
# `counts` — a data frame containing the design factor columns (typically the
#            analysis frame itself) from which the cell n are tabulated; or a
#            data frame that already carries an `n` column keyed by the factors.
#            NULL leaves n as NA.
#
# Returns: data.frame(<factors>, n, emmean, SE, df, value, lo, hi), where
# `value`, `lo` and `hi` are inv(emmean) and inv(emmean -/+ SE) -- the adjusted
# mean and its standard-error band on the response scale. The band is built from
# the SE, not from the confidence limits, because that is what the figure shows.
sp_adjusted_means <- function(fit, factors, inv = NULL, counts = NULL) {
  spec <- stats::as.formula(paste("~", paste(factors, collapse = "*")))
  emm  <- as.data.frame(emmeans::emmeans(fit, specs = spec))

  key <- function(d) do.call(paste, c(lapply(factors, function(f) as.character(d[[f]])),
                                      list(sep = "\r")))
  n <- rep(NA_integer_, nrow(emm))
  if (!is.null(counts)) {
    counts <- as.data.frame(counts)
    miss <- setdiff(factors, names(counts))
    if (length(miss))
      stop("sp_adjusted_means(): `counts` lacks the factor column(s): ",
           paste(miss, collapse = ", "))
    if ("n" %in% names(counts)) {
      n <- counts$n[match(key(emm), key(counts))]
    } else {
      tab <- table(key(counts))
      n <- as.integer(tab[key(emm)]); n[is.na(n)] <- 0L
    }
  }

  bt <- if (is.null(inv)) function(y) y else inv
  out <- emm[, c(factors, "emmean", "SE", "df")]
  out$n     <- n
  out$value <- bt(emm$emmean)
  out$lo    <- bt(emm$emmean - emm$SE)
  out$hi    <- bt(emm$emmean + emm$SE)
  out[, c(factors, "n", "emmean", "SE", "df", "value", "lo", "hi")]
}


# --- sp_simple_effects -------------------------------------------------------
# CONCEPT: decompose an interaction -- contrast one factor within each level of
# another, against the model's pooled error. Called twice, once per direction,
# and the two calls together form the planned family that `n_tests` corrects.
#
# DIRECTION OF THE CONTRAST: "revpairwise" gives later level minus earlier level,
# i.e. Severe - Mild-Moderate and TMJD - control. That is the direction the
# manuscript reports (the negative t within the Severe profile means controls
# exceeded TMD participants), so the sign of every reported contrast follows from
# the factor level order fixed by the loader.
#
# adjust = "none" is explicit: emmeans must not apply its own multiplicity
# correction, because the correction that is reported is Bonferroni across the
# whole planned family of `n_tests` contrasts, applied here as p * n_tests
# capped at 1. Letting emmeans adjust as well would correct twice.
#
# Returns: data.frame(of, within, contrast, at, estimate, SE, df, t_ratio, p,
#                     p_bonferroni, n_tests). `at` is the level of `within`.
sp_simple_effects <- function(fit, of, within, n_tests) {
  spec <- stats::as.formula(paste("~", of, "|", within))
  ct   <- as.data.frame(summary(
    emmeans::contrast(emmeans::emmeans(fit, specs = spec), method = "revpairwise"),
    adjust = "none"))

  data.frame(of           = of,
             within       = within,
             contrast     = as.character(ct$contrast),
             at           = as.character(ct[[within]]),
             estimate     = ct$estimate,
             SE           = ct$SE,
             df           = ct$df,
             t_ratio      = ct$t.ratio,
             p            = ct$p.value,
             p_bonferroni = pmin(1, ct$p.value * n_tests),
             n_tests      = n_tests,
             row.names    = NULL)
}


# --- sp_adjusted_values ------------------------------------------------------
# CONCEPT: the per-participant values a covariate-adjusted plot should show --
# the fitted cell mean at the covariate means, plus that participant's residual.
# This is the point cloud of Figure 6.
#
# It lives in the library rather than in the figure script so that it provably
# uses the same fitted model as the reported statistics, and it is built from the
# SAME emmeans cell means that sp_adjusted_means() returns, so the cloud is
# guaranteed to be centered on the plotted means. (Predicting at an arbitrary
# reference level of a factor covariate instead would shift the whole cloud by a
# constant relative to those means.)
#
# Returns a named numeric vector on the MODEL scale, aligned with and named by
# the rows of model.frame(fit) -- i.e. the rows actually used in the fit. Back-
# transform it with the same inverse passed to sp_adjusted_means().
sp_adjusted_values <- function(fit, factors) {
  spec <- stats::as.formula(paste("~", paste(factors, collapse = "*")))
  emm  <- as.data.frame(emmeans::emmeans(fit, specs = spec))
  mf   <- stats::model.frame(fit)

  key <- function(d) do.call(paste, c(lapply(factors, function(f) as.character(d[[f]])),
                                      list(sep = "\r")))
  cell <- emm$emmean[match(key(mf), key(emm))]
  out  <- cell + stats::residuals(fit)
  stats::setNames(as.numeric(out), rownames(mf))
}


# =============================================================================
# SECTION 5 — ONE-WAY ANOVA BATTERY (PSQI COMPONENTS BY PROFILE)
# =============================================================================

# --- .sp_group_desc (internal) -----------------------------------------------
# Per-group mean, SD and n for one variable. Factored out because the battery
# needs descriptives for the invariant outcome too, which cannot be tested.
.sp_group_desc <- function(df, dv, group_col) {
  g   <- df[[group_col]]
  lev <- if (is.factor(g)) levels(g) else sort(unique(as.character(g)))
  y   <- as.numeric(df[[dv]])
  out <- data.frame(dv = dv, stringsAsFactors = FALSE)
  for (l in lev) {
    yi <- y[as.character(g) == l]
    out[[paste0("M_",  l)]] <- mean(yi, na.rm = TRUE)
    out[[paste0("SD_", l)]] <- stats::sd(yi, na.rm = TRUE)
  }
  out$n <- sum(!is.na(y) & !is.na(g))
  out
}


# --- sp_oneway_anova ---------------------------------------------------------
# CONCEPT: does one variable differ between the levels of one grouping? One-way
# ANOVA with eta squared, for any variable and any grouping.
#   eta2 = SS_group / (SS_group + SS_residual)
# which for a single-factor model is both eta squared and partial eta squared.
#
# Returns NULL when the variable has no variance in the analytic sample. That is
# not an error condition here but a substantive result: PSQI component C4
# (Habitual Sleep Efficiency) is nonzero only in the excluded cluster and is
# therefore invariant among the retained participants, so it cannot be tested.
# Callers must handle NULL; sp_anova_battery() does, and records it.
#
# Returns: data.frame(dv, M_<level>, SD_<level>, ..., n, F, df1, df2, p, eta2).
sp_oneway_anova <- function(df, dv, group_col) {
  y <- as.numeric(df[[dv]])
  v <- stats::var(y, na.rm = TRUE)
  if (!is.finite(v) || v == 0 || length(unique(y[!is.na(y)])) < 2L) return(NULL)

  desc <- .sp_group_desc(df, dv, group_col)
  fml  <- stats::as.formula(paste(dv, "~", group_col))
  a    <- stats::anova(stats::lm(fml, data = df))
  ssg  <- a[group_col, "Sum Sq"]; sse <- a["Residuals", "Sum Sq"]

  cbind(desc,
        data.frame(F    = a[group_col, "F value"],
                   df1  = a[group_col, "Df"],
                   df2  = a["Residuals", "Df"],
                   p    = a[group_col, "Pr(>F)"],
                   eta2 = ssg / (ssg + sse)))
}


# --- sp_anova_battery --------------------------------------------------------
# CONCEPT: the one-way ANOVA applied across a set of variables, with a shared
# Bonferroni threshold. Used once, for the seven PSQI components and the total.
#
# A variable with no variance yields a row carrying its descriptives with the
# test statistics NA and skipped = TRUE, so the invariant component appears in
# the table as omitted rather than silently vanishing from it.
#
# Returns one row per variable with columns:
#   dv, label, M_<level>, SD_<level>, ..., n, F, df1, df2, p, eta2,
#   sig, alpha, skipped, n_tested, n_significant
# where n_tested counts the variables actually testable and n_significant those
# reaching p < alpha (both constant down the column, so either can be read off a
# single row).
sp_anova_battery <- function(df, dvs, labels, group_col, alpha) {
  if (!exists("sp_stars", mode = "function"))
    stop("sp_anova_battery(): sp_stars() not found. Source the I/O module ",
         "(codes/00_lib.R) so tables and figures share one significance rule.")
  if (length(labels) != length(dvs))
    stop("sp_anova_battery(): `labels` must be the same length as `dvs`.")

  rows <- lapply(seq_along(dvs), function(i) {
    v   <- dvs[i]
    res <- sp_oneway_anova(df, v, group_col)
    if (is.null(res)) {
      res <- cbind(.sp_group_desc(df, v, group_col),
                   data.frame(F = NA_real_, df1 = NA_integer_, df2 = NA_integer_,
                              p = NA_real_, eta2 = NA_real_))
      skipped <- TRUE
    } else {
      skipped <- FALSE
    }
    cbind(data.frame(dv = v, label = labels[i], stringsAsFactors = FALSE),
          res[, setdiff(names(res), "dv"), drop = FALSE],
          data.frame(sig     = if (skipped) "" else sp_stars(res$p, alpha),
                     alpha   = alpha,
                     skipped = skipped,
                     stringsAsFactors = FALSE))
  })
  out <- do.call(rbind, rows)
  out$n_tested      <- sum(!out$skipped)
  out$n_significant <- sum(!out$skipped & out$p < alpha, na.rm = TRUE)
  out
}

# =============================================================================
# End of lib_stats.R
# =============================================================================
