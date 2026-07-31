# =============================================================================
# lib_io.R — the I/O layer of the Sleep_Phenotypes reproduction repo
#
# WHAT THIS DOES
#   The four things every step needs and none of them should re-implement:
#     sp_log()          one progress line, to stdout, timestamped
#     sp_write()        THE canonical writer for outputs/*.csv
#     sp_read_output()  THE canonical reader for outputs/*.csv
#     sp_stars()        THE single significance-marker rule, shared by the
#                       ANOVA batteries and by Figure 3
#
#   Why these four live together and are used everywhere: a table and a figure
#   that print the same quantity must obtain it the same way. sp_write() and
#   sp_read_output() are an exact round trip (same quoting, same encoding, same
#   NA convention), so a number written by 01_analysis.R is the number 02 and 03
#   read back. sp_stars() is called, never re-defined, so a star on a figure and
#   a star in a table cannot come to mean different things.
#
# WHAT IT READS   Only what a caller asks it to read, from outputs/.
# WHAT IT WRITES  Only what a caller asks it to write, into outputs/. It creates
#                 no file of its own and has no side effect when sourced.
#
# HOW TO RUN
#   Not run directly. Sourced through the umbrella library:
#       source("codes/00_lib.R")
#   Parse check:
#       module load R/4.5 && Rscript -e 'invisible(parse("codes/lib_io.R"))'
#
# DATA-GOVERNANCE CONTRACT
#   outputs/ is AGGREGATE ONLY. sp_write() is the only writer the steps use, and
#   nothing participant-level is ever handed to it. Participant-level values are
#   plotted (Figures 1, 3, 6) but never written out. See .gitignore.
#
# CONVENTIONS
#   US English. Fractional numbers keep their leading zero (0.005, never .005).
# =============================================================================


# --- sp_log ------------------------------------------------------------------
# CONCEPT: one line of progress, on stdout, so that the master runner's `tee`
# captures it in outputs/run_<UTC>.log byte-for-byte as the terminal showed it.
#
# Accepts either a literal string or an sprintf template plus arguments — never
# both, so a message containing a stray "%" (a percentage in a log line, say)
# cannot be reinterpreted as a format string and abort a run over a log message.
#
# Written to stdout rather than through message(), which goes to stderr: with
# stderr the ordering of progress lines against the steps' own output is not
# guaranteed, and an interleaved log is not a transcript.
sp_log <- function(fmt = "", ...) {
  line <- if (length(list(...))) sprintf(fmt, ...) else as.character(fmt)
  cat(format(Sys.time(), "%H:%M:%S"), "| ", paste(line, collapse = "\n"), "\n", sep = "")
  utils::flush.console()
  invisible(NULL)
}


# --- sp_stars ----------------------------------------------------------------
# CONCEPT: the significance marker for a p value, under ONE rule for the whole
# repository. The rule is the published one (Figure 3 caption):
#     ***  p < 0.001      **  p < 0.01      *  p < alpha
# `alpha` is the family's Bonferroni-corrected threshold, passed in by the
# caller — the batteries carry their own alpha, so this function never has to
# know which family it is marking.
#
# Vectorized, and NA-safe: a test that could not be run (an invariant outcome,
# for instance) has no p value and therefore no marker, rather than a spurious
# blank-but-significant one.
sp_stars <- function(p, alpha = 0.05) {
  p <- suppressWarnings(as.numeric(p))
  out <- ifelse(is.na(p), "",
         ifelse(p < 0.001, "***",
         ifelse(p < 0.01,  "**",
         ifelse(p < alpha, "*", ""))))
  as.character(out)
}


# --- sp_write ----------------------------------------------------------------
# CONCEPT: write one result to outputs/ as a CSV, the same way every time.
#
#   x       a data frame (or anything as.data.frame() accepts)
#   paths   the sp_paths() list; only $outputs is used
#   name    the file name, e.g. "02_pca_eigenvalues.csv"
#   digits  optional: round every numeric column to this many decimals BEFORE
#           writing. Used only where the file is a rendering rather than a
#           result (the stored correlation matrix), so that full precision is
#           the default and rounding is always a deliberate, visible choice.
#   subdir  optional sub-folder of outputs/ (02_tables.R writes to tables/).
#
# NO TIMESTAMP IS EVER WRITTEN INTO A RESULT FILE. Two runs over unchanged
# inputs must produce byte-identical CSVs; a timestamp inside the file would
# make every run look like a change. Provenance belongs in the run log.
#
# row.names = FALSE always: a row name column is an artifact of R's data frames,
# not a result, and it silently shifts every downstream column resolver by one.
sp_write <- function(x, paths, name, digits = NULL, subdir = NULL, quiet = FALSE) {
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  if (!is.null(digits)) {
    num <- vapply(x, is.numeric, logical(1))
    x[num] <- lapply(x[num], round, digits = digits)
  }
  dir <- if (is.null(subdir)) paths$outputs else file.path(paths$outputs, subdir)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(dir, name)
  utils::write.csv(x, path, row.names = FALSE)
  if (!quiet) sp_log("wrote outputs/%s (%d x %d)",
                     if (is.null(subdir)) name else file.path(subdir, name),
                     nrow(x), ncol(x))
  invisible(path)
}


# --- sp_read_output ----------------------------------------------------------
# CONCEPT: read back a file sp_write() wrote, without changing it.
#
#   check.names = FALSE      the correlation matrix's column names are the
#                            outcome LABELS ("Obsessive-Compulsive", "PANAS
#                            Positive Affect"). R's default name mangling would
#                            turn them into "Obsessive.Compulsive" and the
#                            figure's label matching would silently fail.
#   stringsAsFactors = FALSE labels are text, not levels; a factor here would
#                            reorder rows the moment anything sorted them.
#
# The argument names `paths` and `name` are part of the contract: 02_tables.R
# checks this function's formals by name before calling it, so that a library
# with a different signature is not called with the wrong arguments.
sp_read_output <- function(paths, name, subdir = NULL) {
  dir  <- if (is.null(subdir)) paths$outputs else file.path(paths$outputs, subdir)
  path <- file.path(dir, name)
  if (!file.exists(path)) {
    stop("ERROR: outputs/", if (is.null(subdir)) name else file.path(subdir, name),
         " not found.\nRun the analysis step that writes it first:",
         "\n    Rscript codes/00_run_all.R", call. = FALSE)
  }
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

# =============================================================================
# End of lib_io.R
# =============================================================================
