# ==============================================================================
# 00_run_all.R — master runner for the Sleep_Phenotypes reproduction repo
#
# WHAT THIS SCRIPT DOES
#   Runs the whole reproduction, in order, with preflight checks that fail early
#   and say what to do about it:
#
#     preflight   repo layout          -> codes/ present, outputs/ and figures/ created
#                 R and packages       -> every package the pipeline calls is installed
#                 the input workbook   -> exactly one *.xlsx in data/ (or --data PATH)
#                 the library contract -> the shared libraries define every name the
#                                         analysis and figure scripts are written against
#     step 1      codes/01_analysis.R  -> every statistic, one CSV per result, in outputs/
#     step 2      codes/02_tables.R    -> the publication tables, in outputs/tables/
#     step 3      codes/03_figures.R   -> the six manuscript figures, in figures/
#     manifest    every file in outputs/ and figures/, marked new / updated / unchanged
#
#   Each step is timed and each step runs in its OWN R process, so no option
#   (contrasts, mc.cores), no attached package and no random-number state can
#   leak from one step into the next. That isolation is part of the
#   reproducibility claim, not a convenience.
#
# WHAT IT READS
#   codes/*.R          the shared libraries and the three numbered steps
#   data/<one>.xlsx    only indirectly: this script locates the workbook and
#                      checksums it for the log. It never opens it.
#
# WHAT IT WRITES
#   outputs/run_<UTC>.log   a transcript of the run, byte-identical to what the
#                           terminal showed, with a provenance header (host, R
#                           version, package versions, the resolved data path and
#                           its md5). Everything else in outputs/ and figures/ is
#                           written by the steps themselves, never by this file.
#
# HOW TO RUN
#   module load R/4.5
#   Rscript codes/00_run_all.R                  # from anywhere; the root is resolved
#                                               # from this file's own path
#   Rscript codes/00_run_all.R --help           # options
#
# EXIT CODES  (so the run can be driven from a shell script or a job array)
#   0  success
#   1  a step failed
#   2  no input spreadsheet in data/
#   3  more than one spreadsheet in data/
#   4  Rscript could not be located
#   5  required R package(s) missing
#   6  the shared libraries do not satisfy the contract the steps are written to
#
# WHY THIS FILE IS INERT WHEN SOURCED — DO NOT REMOVE THE GUARD
#   01_analysis.R, 02_tables.R and 03_figures.R each pull in the shared libraries
#   by globbing codes/00_*.R. This file matches that glob. Without a guard, every
#   step would source the runner and the runner would start another run: an
#   unbounded recursion. The guard below therefore executes nothing unless this
#   file is the script R was actually invoked with AND no run is already in
#   progress (SP_RUN_ALL_ACTIVE). Sourced from anywhere else it defines one
#   logical value and stops. If the runner is ever renamed, rename it in the
#   guard too.
#
# CONVENTIONS
#   US English. Fractional numbers keep their leading zero (0.5, never .5).
# ==============================================================================


# --- The guard. See the header. ----------------------------------------------
.sp_run_all_is_main <- local({
  if (nzchar(Sys.getenv("SP_RUN_ALL_ACTIVE"))) {
    FALSE                       # a run is already in progress: this is a step
  } else {
    hit <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    length(hit) > 0L &&
      identical(basename(sub("^--file=", "", hit[length(hit)])), "00_run_all.R")
  }
})


if (.sp_run_all_is_main) {

# ==============================================================================
# 1. Constants: what the pipeline is made of
# ==============================================================================

# The steps, in run order. Discovered by pattern rather than named one by one, so
# adding codes/04_something.R puts it in the run without editing this file. The
# 00_ prefix is reserved for libraries and for this runner, and is excluded
# separately (list.files() takes no perl = TRUE, so no negative lookahead here).
SP_STEP_PATTERN  <- "^[0-9]{2}_.*\\.R$"
SP_STEP_RESERVED <- "^00_"

# Packages the pipeline actually calls. Required = a call exists in codes/;
# optional = present in the documented environment but not currently called, and
# listed only so the log records the environment completely.
SP_PKGS_REQUIRED <- c("readxl", "psych", "car", "emmeans",
                      "ggplot2", "patchwork", "ggdendro", "ggrepel", "scales")
SP_PKGS_OPTIONAL <- c("cluster", "dplyr", "tidyr", "dendextend")

# The library contract: every name 01_analysis.R and 03_figures.R are written
# against. Checked once, up front, so a missing library fails here with a list of
# what is absent instead of dying two hundred lines into a step on an unknown
# symbol. Keep in step with codes/FUNCTIONS.md.
SP_CONTRACT_FUNCTIONS <- c(
  # paths, I/O, logging
  "sp_paths", "sp_data_file", "sp_load_raw", "sp_write", "sp_read_output",
  "sp_log", "sp_stars", "sp_cols", "sp_labels",
  # sample construction
  "sp_complete", "sp_require_cols", "sp_describe_group", "sp_chisq",
  # profiling
  "sp_pca", "sp_ward_cut", "sp_derive_profiles", "sp_invariance",
  # correlation and dimensionality
  "sp_corr_summary", "sp_block_range", "sp_kmo", "sp_parallel", "sp_efa1",
  # the single Type III / sum-to-zero modelling path
  "sp_transforms", "sp_pick_transform", "sp_residualize", "sp_ancova",
  "sp_effects", "sp_ancova_battery", "sp_mancova", "sp_adjusted_means",
  "sp_simple_effects", "sp_adjusted_values", "sp_oneway_anova",
  "sp_anova_battery")

SP_CONTRACT_CONSTANTS <- c(
  "SP_SEED", "SP_PA_ITER", "SP_PA_QUANTILE", "SP_ALPHA",
  "SP_PSQI_COMPONENTS", "SP_PSQI_TOTAL",
  "SP_SCL_SUBSCALES", "SP_SCL_ZERO_INFLATED", "SP_BVS_SUBSCALES",
  "SP_PANAS_PA", "SP_PANAS_NA", "SP_STAI", "SP_GSI",
  "SP_OUTCOMES_11", "SP_OUTCOMES_10", "SP_COMPOSITES", "SP_COMPOSITES_RESID",
  "SP_AGE", "SP_SEX", "SP_SEX_LEVELS", "SP_GROUP", "SP_GROUP_LEVELS",
  "SP_PROFILE", "SP_PROFILE_LABELS", "SP_PPT_SITES", "SP_ANALYSIS_VARS")

SP_RULE <- strrep("━", 78)   # heavy horizontal, for step banners


# ==============================================================================
# 2. Logging: one line goes to the terminal and to the run log, always both
# ==============================================================================

# Set once outputs/ exists. Until then say() prints to the terminal only, which
# is the right behaviour for a failure that happens before there is a place to
# write a log to.
SP_LOG_PATH <- NULL

# say(): the runner's only output channel. Accepts either a literal character
# vector or an sprintf template plus arguments -- never both, so a message
# containing a stray "%" cannot be reinterpreted as a format string.
say <- function(x = "", ...) {
  line <- if (length(list(...))) sprintf(x, ...) else as.character(x)
  txt  <- paste0(paste0(line, collapse = "\n"), "\n")
  cat(txt)
  if (!is.null(SP_LOG_PATH)) cat(txt, file = SP_LOG_PATH, append = TRUE)
  invisible(NULL)
}

# die(): report and stop with a specific exit code. The message is written to the
# log as well when there is one, so a failed run is diagnosable from the log
# alone. runLast = FALSE keeps .Last from running on the way out.
die <- function(status, ...) {
  say("")
  say(paste0(c(...), collapse = ""))
  say("")
  quit(save = "no", status = status, runLast = FALSE)
}

# Human-readable file size. Base 1024, one decimal above a kilobyte.
fmt_size <- function(bytes) {
  vapply(bytes, function(b) {
    if (is.na(b))          "?"
    else if (b < 1024)     sprintf("%d B",    as.integer(b))
    else if (b < 1024^2)   sprintf("%.1f KB", b / 1024)
    else                   sprintf("%.1f MB", b / 1024^2)
  }, character(1))
}

fmt_secs <- function(s) {
  if (s < 60) sprintf("%.1f s", s) else sprintf("%d m %02.0f s", as.integer(s) %/% 60L, s %% 60)
}


# ==============================================================================
# 3. Command line
# ==============================================================================

SP_USAGE <- c(
  "Usage: Rscript codes/00_run_all.R [OPTIONS]",
  "",
  "Reproduces every number, table and figure in the manuscript and the",
  "Supplemental Material from the spreadsheet in data/.",
  "",
  "Options",
  "  --only 01,03      run only these numbered steps (comma-separated)",
  "  --data PATH       use this spreadsheet instead of discovering one in data/",
  "  --clean           delete everything in outputs/ and figures/ before running",
  "                    (data/ is never touched)",
  "  --no-lib-check    skip the library-contract preflight",
  "  -h, --help        show this message",
  "",
  "Steps",
  "  01_analysis.R     every statistic, one CSV per result, into outputs/",
  "  02_tables.R       the publication tables, into outputs/tables/",
  "  03_figures.R      the six manuscript figures, into figures/",
  "",
  "Exit codes",
  "  0 success  1 step failed  2 no spreadsheet  3 several spreadsheets",
  "  4 no Rscript  5 missing package(s)  6 library contract not satisfied")

parse_args <- function(argv) {
  opt <- list(only = character(0), data = NA_character_,
              clean = FALSE, lib_check = TRUE)
  i <- 1L
  # A value may be attached (--only=01,03) or separate (--only 01,03); both are
  # accepted because both are what people type.
  take <- function(flag, cur) {
    if (grepl("=", cur, fixed = TRUE)) {
      sub("^[^=]*=", "", cur)
    } else {
      i <<- i + 1L
      if (i > length(argv)) die(1L, "ERROR: ", flag, " needs a value.")
      argv[i]
    }
  }
  while (i <= length(argv)) {
    a <- argv[i]
    key <- sub("=.*$", "", a)
    switch(key,
      "-h"             = { say(SP_USAGE); quit(save = "no", status = 0L, runLast = FALSE) },
      "--help"         = { say(SP_USAGE); quit(save = "no", status = 0L, runLast = FALSE) },
      "--only"         = opt$only  <- trimws(strsplit(take("--only", a), "[,[:space:]]+")[[1]]),
      "--data"         = opt$data  <- take("--data", a),
      "--clean"        = opt$clean <- TRUE,
      "--no-lib-check" = opt$lib_check <- FALSE,
      die(1L, "ERROR: unknown option '", a, "'. Try --help."))
    i <- i + 1L
  }
  opt$only <- opt$only[nzchar(opt$only)]
  opt
}

opt <- parse_args(commandArgs(trailingOnly = TRUE))


# ==============================================================================
# 4. Preflight
# ==============================================================================

## --- 4.1 The repo -----------------------------------------------------------
## Resolved from this file's own path, so the runner works from any working
## directory. $SP_REPRO_ROOT wins when it is set, which is how a caller can point
## the run at a checkout other than the one the script lives in.
root <- local({
  env <- Sys.getenv("SP_REPRO_ROOT", "")
  if (nzchar(env) && dir.exists(env)) {
    normalizePath(env, mustWork = TRUE)
  } else {
    hit  <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    here <- dirname(normalizePath(sub("^--file=", "", hit[length(hit)]), mustWork = TRUE))
    normalizePath(file.path(here, ".."), mustWork = TRUE)
  }
})
codes_dir   <- file.path(root, "codes")
data_dir    <- file.path(root, "data")
outputs_dir <- file.path(root, "outputs")
figures_dir <- file.path(root, "figures")

if (!dir.exists(codes_dir)) {
  die(1L, "ERROR: ", root, " does not look like the reproduction repo: no codes/.\n",
      "Set SP_REPRO_ROOT to the repo root, or run codes/00_run_all.R from inside it.")
}

if (opt$clean) {
  # Only ever inside outputs/ and figures/, and .gitkeep survives so the folder
  # layout is preserved. data/ is not referenced here at all.
  for (d in c(outputs_dir, figures_dir)) {
    if (dir.exists(d)) {
      f <- list.files(d, all.files = TRUE, recursive = TRUE, full.names = TRUE,
                      no.. = TRUE)
      f <- f[basename(f) != ".gitkeep"]
      unlink(f, recursive = TRUE)
    }
  }
}

dir.create(outputs_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)

# The log exists from here on, so every message below is captured.
started     <- Sys.time()
stamp       <- format(started, "%Y%m%dT%H%M%SZ", tz = "UTC")
SP_LOG_PATH <- file.path(outputs_dir, paste0("run_", stamp, ".log"))
cat("", file = SP_LOG_PATH)

say(SP_RULE)
say("Sleep_Phenotypes | reproduction run | %s UTC", format(started, "%Y-%m-%d %H:%M:%S", tz = "UTC"))
say(SP_RULE)
say("repo root   %s", root)
say("log         outputs/%s", basename(SP_LOG_PATH))

## --- 4.2 Rscript ------------------------------------------------------------
## R.home() is preferred over $PATH: it is by construction the same R that is
## executing this file, so a step can never silently run under a different R than
## the one the log header reports.
##
## Each candidate is SMOKE-TESTED rather than merely checked for existence,
## because on HiPerGator `Rscript` on $PATH is a symlink to a container launcher
## and R.home() reports the path INSIDE that container. Both work, but only from
## inside it -- so "the file is there" is not the same question as "it runs".
rscript <- local({
  cands <- unique(c(file.path(R.home("bin"), "Rscript"), unname(Sys.which("Rscript"))))
  cands <- cands[nzchar(cands)]
  ok <- NA_character_
  for (cand in cands) {
    out <- tryCatch(suppressWarnings(
      system2(cand, "--version", stdout = TRUE, stderr = TRUE)),
      error = function(e) NULL)
    st <- if (is.null(out)) 1L else { s <- attr(out, "status"); if (is.null(s)) 0L else s }
    if (identical(as.integer(st), 0L)) { ok <- cand; break }
  }
  ok
})
if (is.na(rscript)) {
  die(4L, "ERROR: cannot locate a working Rscript.\n",
      "Load the documented environment first:\n",
      "    source /etc/profile.d/modules.sh   # only needed in a non-interactive shell\n",
      "    module load R/4.5")
}
say("R           %s", R.version.string)
say("Rscript     %s", rscript)

## --- 4.3 Packages -----------------------------------------------------------
pkg_version <- function(p) tryCatch(as.character(utils::packageVersion(p)),
                                    error = function(e) NA_character_)
req_v <- vapply(SP_PKGS_REQUIRED, pkg_version, character(1))
opt_v <- vapply(SP_PKGS_OPTIONAL, pkg_version, character(1))
if (anyNA(req_v)) {
  die(5L, "ERROR: required R package(s) not installed: ",
      paste(names(req_v)[is.na(req_v)], collapse = ", "), "\n",
      "Install them into the R 4.5 library, then re-run. On HiPerGator:\n",
      "    module load conda && conda activate base\n",
      "    R -e 'install.packages(c(",
      paste0("\"", names(req_v)[is.na(req_v)], "\"", collapse = ", "), "))'")
}
say("packages    %s", paste(sprintf("%s %s", names(req_v), req_v), collapse = ", "))
if (any(!is.na(opt_v))) {
  ok <- !is.na(opt_v)
  say("            (also present, not called: %s)",
      paste(sprintf("%s %s", names(opt_v)[ok], opt_v[ok]), collapse = ", "))
}

## --- 4.4 The input workbook -------------------------------------------------
## This check is deliberately duplicated in sp_data_file(): a direct
## `Rscript codes/01_analysis.R` must fail with the same actionable message, not
## with a bare read_excel() error about a file that is not there.
msg_no_data <- paste0(
  "ERROR: no input spreadsheet in ", data_dir, "/.\n",
  "This repo ships WITHOUT data: data/ is gitignored and the dataset cannot be\n",
  "redistributed. Copy Master_Merged_By_ID_short.xlsx into ", data_dir, "/\n",
  "and re-run, or point the run at it explicitly:\n",
  "    Rscript codes/00_run_all.R --data /path/to/Master_Merged_By_ID_short.xlsx")

if (!is.na(opt$data)) {
  if (!file.exists(opt$data)) {
    die(2L, "ERROR: the spreadsheet given by --data does not exist: ", opt$data)
  }
  data_file <- normalizePath(opt$data, mustWork = TRUE)
} else {
  if (!dir.exists(data_dir)) die(2L, msg_no_data)
  found <- list.files(data_dir, pattern = "\\.xlsx$", full.names = TRUE)
  found <- found[!grepl("^~\\$", basename(found))]   # Excel lock files
  if (length(found) == 0L) die(2L, msg_no_data)
  if (length(found) > 1L) {
    die(3L, "ERROR: more than one spreadsheet in ", data_dir, "/:\n  ",
        paste(basename(found), collapse = "\n  "),
        "\nLeave exactly one, or name the one to use:\n",
        "    Rscript codes/00_run_all.R --data ", found[1])
  }
  data_file <- normalizePath(found, mustWork = TRUE)
}
# Exported so every step resolves the SAME workbook this preflight checksummed.
Sys.setenv(SP_DATA_FILE = data_file)
say("data        %s", data_file)
say("md5         %s  (%s)",
    unname(tools::md5sum(data_file)), fmt_size(file.info(data_file)$size))

## --- 4.5 The library contract ----------------------------------------------
## The libraries are sourced into a private environment, purely to check that
## they define what the steps are written against. Nothing statistical is run
## here and the environment is discarded: each step sources the libraries itself,
## in its own process.
lib_files <- sort(c(
  setdiff(list.files(codes_dir, pattern = "^00_.*\\.R$", full.names = TRUE),
          file.path(codes_dir, "00_run_all.R")),
  list.files(codes_dir, pattern = "^lib_.*\\.R$", full.names = TRUE)))

if (opt$lib_check) {
  if (length(lib_files) == 0L) {
    die(6L, "ERROR: no shared library found in ", codes_dir, "/.\n",
        "Expected codes/00_*.R (or codes/lib_*.R). Nothing can run without it.")
  }
  LIB <- new.env(parent = globalenv())
  failed <- character(0)
  for (f in lib_files) {
    err <- tryCatch({ sys.source(f, envir = LIB, keep.source = FALSE); NULL },
                    error = function(e) conditionMessage(e))
    if (!is.null(err)) failed <- c(failed, sprintf("%s: %s", basename(f), err))
  }
  missing_fun <- SP_CONTRACT_FUNCTIONS[
    !vapply(SP_CONTRACT_FUNCTIONS, exists, logical(1), envir = LIB, mode = "function")]
  missing_con <- SP_CONTRACT_CONSTANTS[
    !vapply(SP_CONTRACT_CONSTANTS, exists, logical(1), envir = LIB)]

  if (length(failed) || length(missing_fun) || length(missing_con)) {
    parts <- "ERROR: the shared libraries do not satisfy the contract the steps are written to.\n"
    if (length(failed))
      parts <- c(parts, "  library file(s) that would not load:\n",
                 paste0("    ", failed, collapse = "\n"), "\n")
    if (length(missing_fun))
      parts <- c(parts, "  function(s) not defined: ",
                 paste(missing_fun, collapse = ", "), "\n")
    if (length(missing_con))
      parts <- c(parts, "  constant(s) not defined: ",
                 paste(missing_con, collapse = ", "), "\n")
    parts <- c(parts,
      "  libraries found: ",
      if (length(lib_files)) paste(basename(lib_files), collapse = ", ") else "(none)", "\n\n",
      "  01_analysis.R and 02_tables.R source codes/00_*.R; 03_figures.R falls back\n",
      "  to codes/lib_*.R. See codes/FUNCTIONS.md for the registry these names come\n",
      "  from. Re-run with --no-lib-check to attempt the run regardless.")
    die(6L, parts)
  }
  say("libraries   %s (contract satisfied: %d functions, %d constants)",
      paste(basename(lib_files), collapse = ", "),
      length(SP_CONTRACT_FUNCTIONS), length(SP_CONTRACT_CONSTANTS))
  rm(LIB)
} else {
  say("libraries   %s (contract check skipped)",
      if (length(lib_files)) paste(basename(lib_files), collapse = ", ") else "(none found)")
}

## --- 4.6 The steps ----------------------------------------------------------
steps <- sort(list.files(codes_dir, pattern = SP_STEP_PATTERN, full.names = TRUE))
steps <- steps[!grepl(SP_STEP_RESERVED, basename(steps))]
if (length(steps) == 0L) {
  die(1L, "ERROR: no step scripts (codes/NN_*.R, NN >= 01) found in ", codes_dir, "/.")
}
if (length(opt$only)) {
  # Match on the two-digit prefix ("01") or on the file name ("01_analysis.R").
  key  <- sub("_.*$", "", basename(steps))
  keep <- key %in% opt$only | basename(steps) %in% opt$only
  if (!any(keep)) {
    die(1L, "ERROR: --only ", paste(opt$only, collapse = ","),
        " matched no step. Available: ", paste(key, collapse = ", "))
  }
  skipped <- basename(steps)[!keep]
  steps   <- steps[keep]
  if (length(skipped)) say("skipping    %s (--only)", paste(skipped, collapse = ", "))
}
say("steps       %s", paste(basename(steps), collapse = " -> "))


# ==============================================================================
# 5. Run
# ==============================================================================

# What outputs/ and figures/ looked like before the run, so the manifest can say
# which files are new, which were rewritten and which the run did not touch.
snapshot <- function() {
  out <- do.call(rbind, lapply(c("outputs", "figures"), function(folder) {
    d   <- file.path(root, folder)
    if (!dir.exists(d)) return(NULL)
    rel <- list.files(d, recursive = TRUE)
    if (!length(rel)) return(NULL)
    i <- file.info(file.path(d, rel))
    data.frame(path = file.path(folder, rel),
               size = i$size, mtime = as.numeric(i$mtime),
               stringsAsFactors = FALSE)
  }))
  if (is.null(out)) data.frame(path = character(0), size = numeric(0),
                               mtime = numeric(0), stringsAsFactors = FALSE) else out
}
before <- snapshot()

# SP_REPRO_ROOT tells each step where the repo is; SP_RUN_ALL_ACTIVE tells this
# file, when a step sources it through the codes/00_*.R glob, to do nothing.
Sys.setenv(SP_REPRO_ROOT = root, SP_RUN_ALL_ACTIVE = "1")

# Run one step in its own R process. Output is streamed to the terminal AND
# appended to the run log through `tee`, so the two are identical by
# construction; `pipefail` is what keeps tee's exit status from masking R's.
# Where bash is unavailable the output is captured and re-emitted instead, which
# costs the live stream but nothing else.
run_step <- function(script) {
  bash <- unname(Sys.which("bash"))
  if (nzchar(bash)) {
    cmd <- paste("set -o pipefail;", shQuote(rscript), shQuote(script),
                 "2>&1 | tee -a", shQuote(SP_LOG_PATH))
    return(system2(bash, c("-c", shQuote(cmd))))
  }
  out <- suppressWarnings(system2(rscript, shQuote(script),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status")
  say(out)
  if (is.null(status)) 0L else as.integer(status)
}

timings <- data.frame(step = character(0), seconds = numeric(0),
                      status = integer(0), stringsAsFactors = FALSE)

for (i in seq_along(steps)) {
  script <- steps[i]
  say("")
  say(SP_RULE)
  say("[%d/%d] %s", i, length(steps), basename(script))
  say(SP_RULE)

  t0     <- Sys.time()
  status <- run_step(script)
  secs   <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  timings <- rbind(timings, data.frame(step = basename(script), seconds = secs,
                                       status = as.integer(status),
                                       stringsAsFactors = FALSE))

  if (!identical(as.integer(status), 0L)) {
    say("")
    say("FAILED at codes/%s (exit %d) after %s", basename(script),
        as.integer(status), fmt_secs(secs))
    say("Full transcript: outputs/%s", basename(SP_LOG_PATH))
    quit(save = "no", status = 1L, runLast = FALSE)
  }
  say("[%d/%d] %s ok in %s", i, length(steps), basename(script), fmt_secs(secs))
}


# ==============================================================================
# 6. Manifest
# ==============================================================================

after <- snapshot()
# The run log is provenance, not a result; it grows while the manifest is being
# written, so listing its size would be self-referential and wrong.
after <- after[after$path != file.path("outputs", basename(SP_LOG_PATH)), , drop = FALSE]

# EXACT comparison, deliberately. all.equal() would be wrong here: its default
# relative tolerance of 1.5e-8 applied to an epoch timestamp of ~1.8e9 seconds is
# a window of nearly half a minute, so every file rewritten during a fast run
# would be reported as unchanged.
status_of <- function(p, size, mtime) {
  j <- match(p, before$path)
  if (is.na(j)) "new"
  else if (before$mtime[j] != mtime || before$size[j] != size) "updated"
  else "unchanged"
}
after$status <- if (nrow(after)) {
  as.character(mapply(status_of, after$path, after$size, after$mtime))
} else character(0)

say("")
say(SP_RULE)
say("Manifest")
say(SP_RULE)

for (folder in c("outputs", "figures")) {
  rows <- after[startsWith(after$path, paste0(folder, "/")), , drop = FALSE]
  rows <- rows[order(rows$path), , drop = FALSE]
  say("")
  say("%s/  (%d file%s)", folder, nrow(rows), if (nrow(rows) == 1L) "" else "s")
  if (!nrow(rows)) {
    say("  (empty)")
    next
  }
  say(sprintf("  %-9s %-46s %10s", rows$status,
              sub(paste0("^", folder, "/"), "", rows$path), fmt_size(rows$size)))
}

total_secs <- as.numeric(difftime(Sys.time(), started, units = "secs"))
say("")
say(SP_RULE)
say("Timings")
for (i in seq_len(nrow(timings))) {
  say("  %-18s %10s", timings$step[i], fmt_secs(timings$seconds[i]))
}
say("  %-18s %10s", "total", fmt_secs(total_secs))
say(SP_RULE)
say("Run complete: %d file%s in outputs/ and figures/ (%d new, %d updated).",
    nrow(after), if (nrow(after) == 1L) "" else "s",
    sum(after$status == "new"), sum(after$status == "updated"))
say("Transcript: outputs/%s", basename(SP_LOG_PATH))
if (length(opt$only)) {
  say("NOTE: this was a partial run (--only %s); the manifest is not the full set.",
      paste(opt$only, collapse = ","))
}
say(SP_RULE)

quit(save = "no", status = 0L, runLast = FALSE)

}  # end of the .sp_run_all_is_main guard

# ==============================================================================
# End of 00_run_all.R
# ==============================================================================
