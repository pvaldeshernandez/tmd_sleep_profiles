# =============================================================================
# 00_lib.R — the umbrella library of the Sleep_Phenotypes reproduction repo
#
# WHAT THIS DOES
#   Nothing of its own. It sources the three library modules, in the one order
#   in which they make sense, so that every step script needs exactly one line:
#
#       invisible(lapply(sort(list.files(codes, "^00_.*\\.R$", full.names = TRUE)), source))
#
#   That is the convention 01_analysis.R, 02_tables.R and 03_figures.R all use:
#   they glob codes/00_*.R rather than naming libraries one by one, so splitting
#   or renaming a module cannot leave a step half-wired. This file is what makes
#   that glob resolve to the whole library.
#
#   THE MODULES, IN SOURCE ORDER
#     lib_io.R      logging, the canonical CSV writer/reader, significance stars
#     lib_data.R    paths, the input workbook, EVERY column-name constant, the
#                   PSQI -> PCA -> Ward profile derivation, complete-case rules
#     lib_stats.R   the statistical engine: correlation structure, KMO, parallel
#                   analysis, one-factor ML EFA, residualization, transforms,
#                   and the single Type III / sum-to-zero modelling path
#
#   WHY THIS ORDER. lib_stats.R's default arguments reference constants defined
#   in lib_data.R (SP_SEED, SP_PA_ITER, SP_PA_QUANTILE) and its batteries call
#   sp_stars() from lib_io.R. R evaluates default arguments lazily, so the order
#   is not strictly required for the file to load — but it is the order in which
#   the dependencies actually run, and loading in dependency order is what makes
#   a load failure point at the module that caused it.
#
# WHAT IT READS   The three sibling modules in codes/. Nothing else.
# WHAT IT WRITES  Nothing. Sourcing the library must have no effect other than
#                 defining objects.
#
# HOW TO RUN
#   Not run directly.
#       source("codes/00_lib.R")          # from the repo root
#   Parse check:
#       module load R/4.5 && Rscript -e 'invisible(parse("codes/00_lib.R"))'
#
# WHY source(local = TRUE) AND NOT source()
#   The master runner loads the libraries with sys.source() into a PRIVATE
#   environment, purely to check that they satisfy the contract the steps are
#   written to, and then discards it. A bare source() defaults to local = FALSE,
#   which evaluates in the global environment regardless — the modules would
#   land in globalenv() and the contract check would pass on the wrong
#   environment. local = TRUE evaluates in whichever environment this file is
#   itself being evaluated in, so the umbrella works identically under source()
#   from a step script and under sys.source() from the runner.
#
# CONVENTIONS
#   US English. Fractional numbers keep their leading zero (0.05, never .05).
# =============================================================================

# --- Locate the module directory ---------------------------------------------
# Every caller of this file lives in codes/ (the three steps and the runner), so
# the directory of the script R was invoked with is the module directory. The
# environment variable the runner exports wins when it is set, which is how a
# caller can point a run at a checkout other than the one it was launched from.
.sp_lib_dir <- local({
  env <- Sys.getenv("SP_REPRO_ROOT", "")
  if (nzchar(env) && dir.exists(file.path(env, "codes"))) {
    return(normalizePath(file.path(env, "codes"), mustWork = TRUE))
  }
  hit <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(hit)) {
    d <- dirname(normalizePath(sub("^--file=", "", hit[length(hit)]), mustWork = FALSE))
    if (dir.exists(d)) return(d)
  }
  d <- getwd()
  if (dir.exists(file.path(d, "codes"))) file.path(d, "codes") else d
})

.sp_lib_modules <- c("lib_io.R", "lib_data.R", "lib_stats.R")

local({
  miss <- .sp_lib_modules[!file.exists(file.path(.sp_lib_dir, .sp_lib_modules))]
  if (length(miss)) {
    stop("ERROR: 00_lib.R cannot find the library module(s): ",
         paste(miss, collapse = ", "), "\n  looked in: ", .sp_lib_dir,
         "\nRun from the reproduction repo, or set SP_REPRO_ROOT to its root.",
         call. = FALSE)
  }
})

for (.sp_mod in .sp_lib_modules) {
  source(file.path(.sp_lib_dir, .sp_mod), local = TRUE)
}
rm(.sp_mod)

# =============================================================================
# End of 00_lib.R
# =============================================================================
