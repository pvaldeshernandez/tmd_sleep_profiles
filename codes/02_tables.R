# ==============================================================================
# 02_tables.R — publication tables (Table 1, Table 2, S1, S2, S3)
#
# WHAT THIS SCRIPT DOES
#   Renders the five tables that appear in the manuscript and the Supplemental
#   Material into (a) formatted, publication-ready CSVs and (b) a plain-text
#   rendering that can be read in a terminal or pasted into a document.
#
#   This script is a PURE FORMATTER. It performs no statistics whatsoever: it
#   does not read data/, does not fit a model, does not resample, and calls no
#   statistical function of the shared libraries. Every number it prints is
#   read from a CSV in outputs/ that an earlier step already computed. The only
#   arithmetic performed here is presentational — rounding, percent signs, and
#   comparing an already-computed p value against an already-computed Bonferroni
#   alpha to decide whether a "*" is printed. If a number is wrong in a table, it
#   is wrong in the source CSV, and this script is not where it gets fixed.
#
#   Consequence of the data-governance contract: outputs/ is aggregate-only, so
#   nothing participant-level can reach these tables even in principle.
#
# READS
#   codes/00_*.R                           OPTIONAL. Sourced when present, for
#                                          sp_paths()/sp_log()/sp_read_output()
#                                          only; base-R fallbacks otherwise, so
#                                          the tables rebuild from a checkout
#                                          with outputs/ but no data/.
#   (from outputs/; the analysis steps write them)
#   01_table1_sample_characteristics.csv   -> Table 1   (by diagnostic group)
#   07_table2_univariate.csv               -> Table 2   (four composite domains)
#   06_tableS1_univariate.csv              -> Table S1  (ten individual outcomes)
#   06_tableS2_parallel.csv                -> Table S2  (parallel analysis)
#   06_tableS3_loadings.csv                -> Table S3  (one-factor ML loadings)
#   06_efa_summary.csv                     -> the S2/S3 notes (% variance, r with
#                                             the held-out GSI anchor, iterations)
#   File names are resolved leniently (an exact match first, then a distinctive
#   pattern), so a renumbering upstream does not silently break this step; an
#   unresolvable or ambiguous source is a hard error, never a quiet skip.
#
# WRITES (all under outputs/tables/; nothing else is touched)
#   Table1.csv  Table2.csv  TableS1.csv  TableS2.csv  TableS3.csv   formatted
#   Table1.txt  Table2.txt  TableS1.txt  TableS2.txt  TableS3.txt   title+table+note
#   all_tables.txt                                                  the five, in order
#   tables_manifest.csv                                             which CSV fed which table
#   No output carries a timestamp, so two runs over unchanged inputs are
#   byte-identical.
#
# HOW TO RUN
#   module load R/4.5
#   Rscript codes/02_tables.R                              # from the repo root
#   SP_REPRO_ROOT=/path/to/repro Rscript /path/to/codes/02_tables.R   # anywhere
#
# NON-OBVIOUS CHOICES, EXPLAINED WHERE THEY BITE
#   * Contrast coding. Every F, p, and eta2p reproduced here comes from a Type III
#     analysis fitted under SUM-TO-ZERO contrasts (contr.sum/contr.poly). That is
#     set once, upstream, inside sp_ancova(). It matters because Type III main
#     effects computed under R's default TREATMENT contrasts are simple effects at
#     the reference level, not main effects — they would populate these tables with
#     wrong numbers that still look plausible. This script therefore refuses to
#     re-fit anything: the only way a table can carry a treatment-contrast number
#     is if the upstream model was mis-specified.
#   * The fa.parallel quantile trap. psych::fa.parallel returns the MEAN simulated
#     eigenvalue in $pc.sim even when a quantile was requested. Table S2 and
#     Figure 5 must show the 95th PERCENTILE. This script reads only an explicitly
#     95th-percentile-named column, never a "mean" column, and hard-fails if the two
#     are identical — which is the fingerprint of the mean having been written under
#     a percentile heading.
#   * Sex coding. Gender is coded 1/2 in the source data and 1 = FEMALE. The
#     labeling happens upstream (01), so this script consumes columns already named
#     Female/Male. The arithmetic check on the mapping is Table 1 itself: the TMD
#     group is 75% female; a reversed mapping would print 75% male.
#   * Bonferroni stars. The tables use ONE star with a single meaning — "survives
#     the Bonferroni-corrected alpha for this family" — taken from the per-row
#     alpha column. This deliberately does not use the three-tier sp_stars()
#     (*/**/***) helper, which encodes .05/.01/.001 and belongs to the figures.
#     Table 2 prints the star on the p column and Table S1 on the F column,
#     matching the published tables.
#   * Number formatting. All fractional numbers are printed with a LEADING ZERO
#     (0.167, not .167) and US English conventions; p values below the printing
#     precision render as "< 0.001".
#   * Superscripts. Partial eta-squared is written "eta2p" as the Unicode
#     "η²p"; the published Table 2 uses a subscript-p glyph, which is
#     rendered here as a plain p so the string survives CSV/terminal round-trips.
# ==============================================================================

## ---------------------------------------------------------------------------
## 0. Repo root, optional shared library, canonical readers
## ---------------------------------------------------------------------------

# Resolve the repo root without guessing: the environment variable the runner
# exports wins, then the executing script's own location, then the working
# directory (which is the repo root when run as documented).
tb_repo_root <- function() {
  env <- Sys.getenv("SP_REPRO_ROOT", "")
  if (nzchar(env) && dir.exists(env)) return(normalizePath(env, mustWork = TRUE))
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg) > 0L) {
    here <- dirname(normalizePath(sub("^--file=", "", arg[[1L]]), mustWork = FALSE))
    return(normalizePath(file.path(here, ".."), mustWork = TRUE))
  }
  normalizePath(getwd(), mustWork = TRUE)
}

TB_ROOT <- tb_repo_root()

# Shared libraries: the repo's codes/00_*.R, globbed and sourced in sorted order
# - the same convention 01_analysis.R uses, so renaming or splitting a library
# cannot leave this script half-wired.
#
# They are OPTIONAL here, and used only for their logger and CSV reader. No
# statistical function of theirs is called by this script. When they are absent
# (or fail to load) the base-R helpers below take over, so the tables can still
# be rebuilt from a checkout that has the committed outputs/ but no data/ and no
# analysis packages installed. A library that fails to source is reported, not
# swallowed.
invisible(lapply(
  sort(list.files(file.path(TB_ROOT, "codes"), pattern = "^00_.*\\.R$", full.names = TRUE)),
  function(f) tryCatch(source(f), error = function(e)
    message("note: could not source ", basename(f), " (", conditionMessage(e),
            "); 02_tables.R will use its own base-R helpers"))))

tb_paths <- function() {
  if (exists("sp_paths", mode = "function")) {
    p <- try(sp_paths(), silent = TRUE)
    if (!inherits(p, "try-error") && is.list(p) &&
        all(c("root", "outputs") %in% names(p))) return(p)
  }
  list(root    = TB_ROOT,
       codes   = file.path(TB_ROOT, "codes"),
       data    = file.path(TB_ROOT, "data"),
       outputs = file.path(TB_ROOT, "outputs"),
       figures = file.path(TB_ROOT, "figures"))
}

tb_log <- function(fmt, ...) {
  msg <- sprintf(fmt, ...)
  if (exists("sp_log", mode = "function")) sp_log("%s", msg)
  else cat(format(Sys.time(), "%H:%M:%S"), "| ", msg, "\n", sep = "")
  invisible(NULL)
}

tb_warn <- function(fmt, ...) tb_log("WARNING: %s", sprintf(fmt, ...))

# Canonical reader for outputs/ when a library provides one (checked by signature
# so a differing library cannot cause a confusing call error), otherwise a
# read.csv with the same contract: verbatim column names, UTF-8, no factors.
tb_read <- function(paths, name) {
  f <- file.path(paths$outputs, name)
  if (!file.exists(f)) {
    stop(sprintf("outputs/%s not found - run the analysis steps before codes/02_tables.R", name),
         call. = FALSE)
  }
  if (exists("sp_read_output", mode = "function") &&
      all(c("paths", "name") %in% names(formals(sp_read_output)))) {
    return(sp_read_output(paths, name))
  }
  utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE,
                  fileEncoding = "UTF-8")
}

## ---------------------------------------------------------------------------
## 1. Formatting primitives (concept-first: they format quantities, not columns)
## ---------------------------------------------------------------------------

# Fixed-decimal formatting. sprintf always emits the leading zero (0.167), which
# is the house style for every fractional number printed by this script.
tb_fmt <- function(x, digits) {
  x <- suppressWarnings(as.numeric(x))
  ifelse(is.na(x), "", sprintf(paste0("%.", digits, "f"), x))
}

# p values: below the printing precision they are reported as "< 0.001", never
# rounded to 0.000 and never printed in scientific notation.
tb_p <- function(p, digits = 3L) {
  p <- suppressWarnings(as.numeric(p))
  floor_val <- 10^(-digits)
  ifelse(is.na(p), "",
         ifelse(p < floor_val, paste0("< ", tb_fmt(floor_val, digits)),
                tb_fmt(p, digits)))
}

tb_pct <- function(x, digits = 1L) {
  s <- tb_fmt(x, digits)
  ifelse(nzchar(s), paste0(s, "%"), "")
}

# A single Bonferroni star: "survives the family-wise alpha carried in the CSV".
# Not the three-tier .05/.01/.001 convention - see the header note.
tb_star <- function(p, alpha) {
  p <- suppressWarnings(as.numeric(p))
  ifelse(!is.na(p) & !is.na(alpha) & p < alpha, " *", "")
}

# Alpha for prose: 0.0125 and 0.005, never 1.25e-02, always with a leading zero.
tb_alpha_str <- function(a) format(a, scientific = FALSE, drop0trailing = TRUE)

tb_word <- function(n) {
  words <- c("one", "two", "three", "four", "five", "six",
             "seven", "eight", "nine", "ten", "eleven", "twelve")
  if (!is.na(n) && n >= 1L && n <= length(words)) words[[n]] else as.character(n)
}

tb_cap <- function(s) paste0(toupper(substring(s, 1, 1)), substring(s, 2))

tb_ordinal <- function(n) {
  n <- round(as.numeric(n))
  suffix <- if (n %% 100 %in% 11:13) "th" else
    switch(as.character(n %% 10), "1" = "st", "2" = "nd", "3" = "rd", "th")
  paste0(n, suffix)
}

## ---------------------------------------------------------------------------
## 2. Locating a source file and a column inside it
## ---------------------------------------------------------------------------

# Column names are matched on a normalized form (lower case, runs of punctuation
# collapsed to "_"), so F_Profile, Profile.F and profile f are all the same key.
tb_norm <- function(x) gsub("_+", "_", gsub("[^a-z0-9]+", "_", tolower(x)))

# Resolve one column from a priority-ordered list of regexes over normalized
# names. Several matches for one pattern is an error, not a coin flip.
tb_col <- function(df, patterns, what, required = TRUE) {
  keys <- tb_norm(names(df))
  for (pat in patterns) {
    hit <- which(grepl(pat, keys))
    if (length(hit) == 1L) return(names(df)[[hit]])
    if (length(hit) > 1L) {
      stop(sprintf("ambiguous %s column: '%s' matches %s",
                   what, pat, paste(names(df)[hit], collapse = ", ")), call. = FALSE)
    }
  }
  if (required) {
    stop(sprintf("could not find the %s column; available columns are: %s",
                 what, paste(names(df), collapse = ", ")), call. = FALSE)
  }
  NA_character_
}

# Vector for a resolved column, or NULL when an optional column is absent.
tb_get <- function(df, patterns, what, required = TRUE) {
  nm <- tb_col(df, patterns, what, required)
  if (is.na(nm)) NULL else df[[nm]]
}

# A quantity that may live in any of several already-loaded tables (for example
# the EFA's % variance, which the writer may put in the loadings file or in the
# summary file). Returns the single unique value, or NULL when optional.
tb_scalar <- function(dfs, patterns, what, required = TRUE) {
  for (df in dfs) {
    if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) next
    nm <- tb_col(df, patterns, what, required = FALSE)
    if (is.na(nm)) next
    v <- unique(df[[nm]][!is.na(df[[nm]])])
    if (length(v) >= 1L) return(v[[1L]])
  }
  if (required) stop(sprintf("could not find %s in any source table", what), call. = FALSE)
  NULL
}

# One scalar that must be constant down a column (alpha, n, df1, df2).
tb_const <- function(df, patterns, what, required = TRUE) {
  v <- tb_get(df, patterns, what, required)
  if (is.null(v)) return(NULL)
  u <- unique(v[!is.na(v)])
  if (length(u) == 0L) return(NULL)
  if (length(u) > 1L) {
    stop(sprintf("%s is not constant in the source table (values: %s)",
                 what, paste(u, collapse = ", ")), call. = FALSE)
  }
  u[[1L]]
}

# Effect x statistic column resolver, tolerant of either word order and of the
# naming variants the analysis steps might use (F_Profile / Profile_F / ...).
TB_EFFECT_PAT <- list(
  profile     = "profile|cluster|phenotype",
  tmd         = "tmd|tmjd|tmj_f|group",
  interaction = "interaction|int|profile_x_tmd|profile_tmd|cluster_tmjd"
)
TB_STAT_PAT <- list(
  F     = "f|f_value|fvalue|f_stat",
  p     = "p|p_value|pvalue|pr|p_val",
  eta2p = "eta2p|eta_2p|etap|eta2|eta|peta|partial_eta|partial_eta2"
)

tb_effect_col <- function(df, effect, stat) {
  eff <- TB_EFFECT_PAT[[effect]]
  sta <- TB_STAT_PAT[[stat]]
  pat <- sprintf("^(%s)_?(%s)$|^(%s)_?(%s)$", sta, eff, eff, sta)
  tb_col(df, pat, sprintf("%s %s", effect, stat))
}

tb_effect_values <- function(df, effect, stat) {
  suppressWarnings(as.numeric(df[[tb_effect_col(df, effect, stat)]]))
}

# Find a source CSV: the contract name first, then a distinctive pattern so an
# upstream renumbering degrades to a logged note instead of a broken run.
tb_find <- function(paths, exact, pattern, what) {
  if (file.exists(file.path(paths$outputs, exact))) return(exact)
  cands <- list.files(paths$outputs, pattern = "\\.csv$")
  hit <- cands[grepl(pattern, tb_norm(cands))]
  if (length(hit) == 1L) {
    tb_log("note: %s resolved to outputs/%s (expected outputs/%s)", what, hit, exact)
    return(hit)
  }
  if (length(hit) > 1L) {
    stop(sprintf("ambiguous source for %s: %s - expected exactly one",
                 what, paste(hit, collapse = ", ")), call. = FALSE)
  }
  stop(sprintf("source for %s not found: expected outputs/%s. Run the analysis steps first.",
               what, exact), call. = FALSE)
}

## ---------------------------------------------------------------------------
## 3. Emitting a table: formatted CSV + aligned plain text
## ---------------------------------------------------------------------------
## A table is a plain list: id, title, header (chr vector), body (chr matrix),
## note (chr scalar, without the leading "Note. "), sources (chr vector).

tb_csv_field <- function(x) paste0("\"", gsub("\"", "\"\"", x), "\"")

tb_write_lines <- function(lines, path) {
  con <- file(path, open = "wb")
  on.exit(close(con), add = TRUE)
  writeLines(enc2utf8(lines), con, useBytes = TRUE)
  invisible(path)
}

# Written by hand rather than through write.csv so the published headers survive
# verbatim (they contain commas and Unicode) and the file is UTF-8 on any locale.
tb_write_csv <- function(tab, path) {
  rows <- apply(rbind(tab$header, tab$body), 1L,
                function(r) paste(tb_csv_field(r), collapse = ","))
  tb_write_lines(unname(rows), path)
}

# Pad to a display width. formatC() pads by bytes, which misaligns any column
# containing a multibyte glyph (eta, the em dash), so padding is done here.
tb_pad <- function(x, width, side) {
  pad <- strrep(" ", pmax(0L, width - nchar(x, type = "width")))
  if (identical(side, "left")) paste0(x, pad) else paste0(pad, x)
}

tb_render_text <- function(tab, width = 100L) {
  m <- rbind(tab$header, tab$body)
  w <- apply(m, 2L, function(col) max(nchar(col, type = "width")))
  side <- c("left", rep("right", ncol(m) - 1L))          # labels left, numbers right
  rows <- unname(apply(m, 1L, function(r)
    paste(mapply(tb_pad, r, w, side, USE.NAMES = FALSE), collapse = "  ")))
  rule <- strrep("-", max(nchar(rows, type = "width")))
  # The note wraps to the table's own width when the table is wider than the
  # default. The title never wraps: it is one logical line, and breaking it would
  # split "df = 1, 73" across lines and spoil copy-paste into a document.
  prose <- max(width, nchar(rule, type = "width"))
  c(strwrap(tab$title, width = nchar(tab$title, type = "width") + 1L),
    rule, rows[[1L]], rule, rows[-1L], rule,
    strwrap(paste("Note.", tab$note), width = prose))
}

tb_emit <- function(tab, dir) {
  csv <- file.path(dir, paste0(tab$id, ".csv"))
  txt <- file.path(dir, paste0(tab$id, ".txt"))
  tb_write_csv(tab, csv)
  lines <- tb_render_text(tab)
  tb_write_lines(lines, txt)
  tb_log("wrote outputs/tables/%s.csv and .txt (%d x %d)",
         tab$id, nrow(tab$body), ncol(tab$body))
  invisible(lines)
}

## ---------------------------------------------------------------------------
## 4. Table builders
## ---------------------------------------------------------------------------

## --- Table 1: sample characteristics by diagnostic group --------------------
## Source layout: one row per group plus a Total row; per-variable M/SD/n/missing
## columns and per-sex-level n/pct columns. The published table is the transpose
## (characteristics down the side, groups across the top), so it is built here.

TB_GROUP_LABEL <- c(total = "Total", control = "Control", controls = "Control",
                    tmjd = "TMD", tmd = "TMD", case = "TMD", cases = "TMD")
TB_GROUP_ORDER <- c("Total", "Control", "TMD")

tb_group_column <- function(df) {
  # The grouping column is the one that carries the "Total" row; fall back to a
  # name match. Value-based detection survives any upstream naming choice.
  for (nm in names(df)) {
    v <- as.character(df[[nm]])
    if (any(tolower(v) %in% "total")) return(nm)
  }
  tb_col(df, c("^group$", "^grp$", "^tmjd_status$", "^tmd_status$", "^diagnostic_group$"),
         "Table 1 grouping")
}

build_table1 <- function(d1, source_name) {
  gcol <- tb_group_column(d1)
  keys <- tb_norm(as.character(d1[[gcol]]))
  labs <- ifelse(keys %in% names(TB_GROUP_LABEL), TB_GROUP_LABEL[keys],
                 tb_cap(as.character(d1[[gcol]])))
  ord  <- c(match(TB_GROUP_ORDER, labs), setdiff(seq_along(labs), match(TB_GROUP_ORDER, labs)))
  ord  <- ord[!is.na(ord)]
  d1   <- d1[ord, , drop = FALSE]
  labs <- labs[ord]

  n_col   <- tb_get(d1, c("^n$", "^n_total$", "^group_n$"), "Table 1 group n", required = FALSE)
  age_m   <- tb_get(d1, c("^(demo_)?age_m$", "^(demo_)?age_mean$", "^m_age$", "^mean_age$"), "age mean")
  age_sd  <- tb_get(d1, c("^(demo_)?age_sd$", "^sd_age$"), "age SD")
  age_n   <- tb_get(d1, c("^(demo_)?age_n$", "^n_age$"), "age n", required = FALSE)
  age_mis <- tb_get(d1, c("^(demo_)?age_missing$", "^missing_age$", "^age_na$"),
                    "age missing", required = FALSE)
  fem_n   <- tb_get(d1, c("^female_n$", "^n_female$", "^female$"), "female n")
  fem_p   <- tb_get(d1, c("^female_pct$", "^female_percent$", "^pct_female$"), "female %")
  mal_n   <- tb_get(d1, c("^male_n$", "^n_male$", "^male$"), "male n")
  mal_p   <- tb_get(d1, c("^male_pct$", "^male_percent$", "^pct_male$"), "male %")

  # Missing-age counts may be given directly or implied by n minus the age n.
  if (is.null(age_mis) && !is.null(age_n) && !is.null(n_col)) age_mis <- n_col - age_n
  if (is.null(age_n) && !is.null(age_mis) && !is.null(n_col)) age_n <- n_col - age_mis

  # Header: "Total (N = 84)" but "Control (n = 52)" - capital N for the whole
  # sample, lower-case n for a subgroup, as in the published table.
  if (is.null(n_col)) {
    tb_warn("Table 1: no group-n column found; headers omit the counts")
    head_groups <- labs
  } else {
    head_groups <- sprintf("%s (%s = %d)", labs,
                           ifelse(labs == "Total", "N", "n"), as.integer(n_col))
  }

  body <- rbind(
    c("Age: M (SD)",   sprintf("%s (%s)", tb_fmt(age_m, 1), tb_fmt(age_sd, 1))),
    c("Female: n (%)", sprintf("%d (%s)", as.integer(fem_n), tb_pct(fem_p, 1))),
    c("Male: n (%)",   sprintf("%d (%s)", as.integer(mal_n), tb_pct(mal_p, 1)))
  )

  note <- "TMD = temporomandibular disorder; M = mean; SD = standard deviation."
  if (!is.null(age_mis) && any(age_mis > 0, na.rm = TRUE)) {
    is_total <- labs == "Total"
    hit <- which(!is_total & age_mis > 0)
    tot <- which(is_total)
    if (length(hit) == 1L && length(tot) == 1L && !is.null(age_n) && !is.null(n_col)) {
      note <- paste(note, sprintf(
        paste("Age was missing for %s %s participant%s; age statistics are therefore based on",
              "n = %d for the %s group and N = %d overall, whereas sex counts include all",
              "%d participants."),
        tb_word(age_mis[[hit]]), labs[[hit]], if (age_mis[[hit]] == 1L) "" else "s",
        as.integer(age_n[[hit]]), labs[[hit]], as.integer(age_n[[tot]]),
        as.integer(n_col[[tot]])))
    } else {
      note <- paste(note, sprintf(
        "Age was missing for %d participant%s, so age statistics are based on fewer participants than the sex counts.",
        as.integer(sum(age_mis[!is_total], na.rm = TRUE)),
        if (sum(age_mis[!is_total], na.rm = TRUE) == 1L) "" else "s"))
    }
  }

  list(id = "Table1",
       title = "Table 1. Sample Characteristics by Diagnostic Group",
       header = c("Characteristic", head_groups),
       body = body, note = note, sources = source_name)
}

## --- Tables 2 and S1: the effect batteries ----------------------------------
## Identical layout (one row per dependent variable; F/p/eta2p for Profile, TMD
## and their interaction), so ONE builder serves both. They differ only in the
## row-label header, the title, the note, and which column carries the star.

TB_ETA <- "η²p"   # eta-squared-p, written with a plain p (see header)

build_effect_table <- function(d, id, table_no, title_stub, label_header,
                               star_on, note_fun, source_name) {
  lab <- tb_get(d, c("^outcome$", "^domain$", "^label$", "^dv_label$", "^variable_label$",
                     "^dv$", "^variable$", "^var$"), sprintf("%s row label", id))
  alpha <- tb_const(d, c("^alpha$", "^alpha_bonferroni$", "^bonferroni_alpha$"),
                    sprintf("%s alpha", id))
  n_val <- tb_const(d, c("^n$", "^n_obs$"), sprintf("%s n", id), required = FALSE)
  df1   <- tb_const(d, c("^df1$", "^df_1$", "^num_df$"), sprintf("%s df1", id), required = FALSE)
  df2   <- tb_const(d, c("^df2$", "^df_2$", "^den_df$", "^df_resid(ual)?$"),
                    sprintf("%s df2", id), required = FALSE)

  effects <- c(Profile = "profile", TMD = "tmd", Interaction = "interaction")
  cols <- list(lab)
  header <- label_header
  for (i in seq_along(effects)) {
    eff <- effects[[i]]
    nm  <- names(effects)[[i]]
    Fv <- tb_effect_values(d, eff, "F")
    pv <- tb_effect_values(d, eff, "p")
    ev <- tb_effect_values(d, eff, "eta2p")
    star <- tb_star(pv, alpha)
    # Table 2 stars the p column, Table S1 stars the F column - as published.
    cols <- c(cols, list(paste0(tb_fmt(Fv, 2), if (identical(star_on, "F")) star else ""),
                         paste0(tb_p(pv),      if (identical(star_on, "p")) star else ""),
                         tb_fmt(ev, 3)))
    header <- c(header, paste(nm, c("F", "p", TB_ETA)))
  }
  body <- do.call(cbind, lapply(cols, as.character))

  # "(N = 79; df = 1, 73)" pins the analytic sample and the residual df on the
  # face of the table. Omitted with a warning rather than invented if absent.
  if (!is.null(n_val) && !is.null(df1) && !is.null(df2)) {
    title <- sprintf("Table %s. %s (N = %d; df = %d, %d)", table_no, title_stub,
                     as.integer(n_val), as.integer(df1), as.integer(df2))
  } else {
    tb_warn("%s: n/df1/df2 not in the source table; the title omits them", id)
    title <- sprintf("Table %s. %s", table_no, title_stub)
  }

  list(id = id, title = title, header = header, body = body,
       note = note_fun(nrow(body), alpha), sources = source_name)
}

tb_note_table2 <- function(k, alpha) {
  sprintf(paste(
    "F-tests from the %s-domain composite MANCOVA (Type III sums of squares, sum-to-zero",
    "contrasts), controlling for age and sex. General Distress was tested without",
    "residualization; Body Vigilance, Positive Affect and Negative Affect were tested with the",
    "general-distress dimension partialled out, so each reflects signal beyond general distress.",
    "%s = partial eta-squared. * survives the Bonferroni-corrected threshold",
    "α = %s (%d tests)."),
    tb_word(k), TB_ETA, tb_alpha_str(alpha), k)
}

tb_note_tableS1 <- function(k, alpha) {
  sprintf(paste(
    "Univariate analyses of covariance on the %s psychological outcomes carried forward after",
    "the exclusion of STAI-Trait, each controlling for age and sex (Type III sums of squares,",
    "sum-to-zero contrasts). %s = partial eta-squared. * survives the Bonferroni-corrected",
    "threshold α = 0.05/%d = %s. These analyses preceded the reduction to composite domains",
    "reported in Table 2 of the manuscript and are provided so that the effect of the reduction",
    "can be inspected outcome by outcome."),
    tb_word(k), TB_ETA, k, tb_alpha_str(alpha))
}

## --- Table S2: parallel analysis --------------------------------------------
## THE fa.parallel TRAP LIVES HERE. psych returns the MEAN simulated eigenvalue
## in $pc.sim even when a quantile is requested. The published comparison is the
## 95th PERCENTILE. Only an explicitly percentile-named column is accepted, a
## mean-named column is never used as a substitute, and the two being identical
## is treated as proof that the mean was written under a percentile heading.

build_tableS2 <- function(d, efa, source_name) {
  comp <- tb_get(d, c("^component$", "^comp$", "^pc$", "^factor$", "^dimension$"),
                 "S2 component", required = FALSE)
  if (is.null(comp)) comp <- seq_len(nrow(d))
  obs <- suppressWarnings(as.numeric(tb_get(
    d, c("^observed$", "^observed_eigenvalue$", "^eigen_obs$", "^obs$", "^eigenvalue$"),
    "S2 observed eigenvalue")))
  q95 <- suppressWarnings(as.numeric(tb_get(
    d, c("^random_q95$", "^random_95th$", "^random_95$", "^q95$", "^sim_q95$",
         "^percentile_95$", "^p95$", "^random_quantile$"),
    "S2 95th-percentile random eigenvalue")))
  rmean <- suppressWarnings(as.numeric(tb_get(
    d, c("^random_mean$", "^pc_sim$", "^sim_mean$", "^mean_random$"),
    "S2 mean random eigenvalue", required = FALSE)))
  if (!is.null(rmean)) {
    if (isTRUE(all.equal(q95, rmean, tolerance = 1e-12))) {
      stop(paste("Table S2: the 95th-percentile and mean random-eigenvalue columns are identical.",
                 "This is the psych::fa.parallel signature - $pc.sim returns the MEAN simulated",
                 "eigenvalue even when a quantile is requested. Fix the parallel-analysis step to",
                 "take the quantile from the first p columns of pa$values."), call. = FALSE)
    }
    if (any(q95 < rmean, na.rm = TRUE)) {
      tb_warn("Table S2: a 95th-percentile value falls below its mean - check for a column swap")
    }
  }
  pct <- suppressWarnings(as.numeric(tb_get(
    d, c("^pct_variance$", "^percent_variance$", "^pct_var$", "^variance_pct$",
         "^prop_variance$", "^pct_of_variance$"), "S2 % of variance")))
  if (abs(sum(pct, na.rm = TRUE) - 100) > 1) {
    tb_warn("Table S2: the %% of variance column sums to %.1f, not 100 - check its scale",
            sum(pct, na.rm = TRUE))
  }
  ret <- tb_get(d, c("^retained$", "^decision$", "^keep$", "^retain$"), "S2 decision")
  decision <- if (is.logical(ret) || all(tolower(as.character(ret)) %in% c("true", "false", "na"))) {
    ifelse(as.logical(ret), "Retained", "—")     # em dash for "not retained"
  } else as.character(ret)

  n_ret  <- sum(decision == "Retained")
  n_iter <- tb_scalar(list(efa, d),
                      c("^pa_iterations$", "^n_iter$", "^iterations$", "^n_sim$", "^nsim$"),
                      "the parallel-analysis iteration count", required = FALSE)
  quant  <- tb_scalar(list(efa, d), c("^pa_quantile$", "^quantile$", "^probs$", "^pa_prob$"),
                      "the parallel-analysis quantile", required = FALSE)
  if (is.null(quant)) {
    tb_warn("Table S2: no quantile recorded upstream; the heading assumes the 95th percentile")
    quant <- 0.95
  }
  pctl <- tb_ordinal(as.numeric(quant) * 100)

  iter_txt <- if (is.null(n_iter)) "random data sets of the same size" else
    sprintf("%s random data sets of the same size", format(as.integer(n_iter), big.mark = ","))
  ret_txt <- if (n_ret == 1L) "Only the first dimension exceeded its random reference." else
    sprintf("%s dimension%s exceeded the random reference.",
            tb_cap(tb_word(n_ret)), if (n_ret == 1L) "" else "s")

  list(id = "TableS2",
       title = sprintf("Table S2. Dimensionality of the %s Psychological Outcomes: Parallel Analysis",
                       tb_cap(tb_word(nrow(d)))),
       header = c("Component", "Observed eigenvalue",
                  sprintf("%s percentile, random data", pctl), "% of variance", "Decision"),
       body = cbind(as.character(comp), tb_fmt(obs, 2), tb_fmt(q95, 2),
                    tb_pct(pct, 1), decision),
       note = sprintf(paste("Parallel analysis compares each observed eigenvalue of the correlation",
                            "matrix with the %s percentile of eigenvalues obtained from %s. %s"),
                      pctl, iter_txt, ret_txt),
       sources = source_name)
}

## --- Table S3: one-factor maximum-likelihood loadings -----------------------

build_tableS3 <- function(d, efa, source_names) {
  lab <- as.character(tb_get(d, c("^outcome$", "^variable$", "^label$", "^item$", "^dv$"),
                             "S3 outcome label"))
  ld  <- suppressWarnings(as.numeric(tb_get(
    d, c("^loading$", "^loadings$", "^ml1$", "^f1$", "^factor1$", "^loading_ml1$", "^ml$"),
    "S3 loading")))
  ord <- order(ld, decreasing = TRUE)   # published order: descending SIGNED loading
  lab <- lab[ord]; ld <- ld[ord]

  # TWO DIFFERENT "% of variance" EXIST AND MUST NOT BE CONFLATED. The first
  # principal COMPONENT accounts for 54.1% (parallel analysis; Table S2 and the
  # Results); the extracted ML FACTOR accounts for the smaller share quoted in
  # this note. Only factor-named columns are accepted, and every pattern is
  # anchored, so a component-variance column (Pct_variance, pct_variance_1)
  # cannot be picked up by mistake.
  var_pct <- tb_scalar(list(efa, d),
                       c("^ml_factor_pct_variance$", "^factor_pct_variance$",
                         "^ml_var_pct$", "^var_pct$", "^variance_explained_factor$"),
                       "the % of variance accounted for by the ML factor")
  r_anchor <- tb_scalar(list(efa, d),
                        c("^r_factor_score_anchor$", "^r_anchor$", "^r_factor_anchor$",
                          "^anchor_r$", "^r_gsi$"),
                        "the correlation between the factor score and the held-out GSI anchor")

  list(id = "TableS3",
       title = "Table S3. Maximum-likelihood one-factor solution",
       header = c("Outcome", "Loading"),
       body = cbind(lab, tb_fmt(ld, 3)),
       note = sprintf(paste(
         "Loadings on the single factor extracted by maximum likelihood from the %s outcomes.",
         "The factor accounted for %s of the variance, and the regression-based factor score",
         "correlated r = %s with the SCL-90-R Global Severity Index, which was held out of the",
         "factor analysis as an external anchor. This is the basis for taking the Global Severity",
         "Index as the index of general distress in the main analyses."),
         tb_word(length(ld)), tb_pct(var_pct, 1), tb_fmt(r_anchor, 2)),
       sources = source_names)
}

## ---------------------------------------------------------------------------
## 5. Main
## ---------------------------------------------------------------------------

main <- function() {
  paths <- tb_paths()
  if (!dir.exists(paths$outputs)) {
    stop(sprintf("outputs/ not found under %s - run the analysis steps first", paths$root),
         call. = FALSE)
  }
  tdir <- file.path(paths$outputs, "tables")
  dir.create(tdir, showWarnings = FALSE, recursive = TRUE)
  tb_log("02_tables.R | root %s", paths$root)
  tb_log("formatting only - no data are read and no statistic is computed here")

  # Resolve every source file up front, so a missing input fails before any
  # output is written rather than half way through.
  f1  <- tb_find(paths, "01_table1_sample_characteristics.csv",
                 "(^|_)table_?1[^0-9]*\\.csv$|sample_characteristics", "Table 1")
  f2  <- tb_find(paths, "07_table2_univariate.csv",
                 "(^|_)table_?2[^0-9]*\\.csv$", "Table 2")
  fs1 <- tb_find(paths, "06_tableS1_univariate.csv",
                 "table_?s_?1[^0-9]*\\.csv$", "Table S1")
  fs2 <- tb_find(paths, "06_tableS2_parallel.csv",
                 "table_?s_?2[^0-9]*\\.csv$|parallel[^0-9]*\\.csv$", "Table S2")
  fs3 <- tb_find(paths, "06_tableS3_loadings.csv",
                 "table_?s_?3[^0-9]*\\.csv$|loadings[^0-9]*\\.csv$", "Table S3")
  fef <- tb_find(paths, "06_efa_summary.csv",
                 "efa[^0-9]*summary[^0-9]*\\.csv$", "the EFA summary (S2/S3 notes)")

  d1  <- tb_read(paths, f1)
  d2  <- tb_read(paths, f2)
  ds1 <- tb_read(paths, fs1)
  ds2 <- tb_read(paths, fs2)
  ds3 <- tb_read(paths, fs3)
  def <- tb_read(paths, fef)

  tables <- list(
    build_table1(d1, f1),
    build_effect_table(
      d2, id = "Table2", table_no = "2",
      title_stub = "Composite-Domain MANCOVA: Profile, TMD Status, and Interaction Effects",
      label_header = "Domain", star_on = "p",
      note_fun = tb_note_table2, source_name = f2),
    build_effect_table(
      ds1, id = "TableS1", table_no = "S1",
      title_stub = paste("Individual-Outcome Analyses of Covariance: Sleep-Severity Profile,",
                         "TMD Status, and Interaction Effects"),
      label_header = "Outcome", star_on = "F",
      note_fun = tb_note_tableS1, source_name = fs1),
    build_tableS2(ds2, def, fs2),
    build_tableS3(ds3, def, c(fs3, fef))
  )

  all_lines <- character(0)
  manifest <- NULL
  for (tab in tables) {
    all_lines <- c(all_lines, tb_emit(tab, tdir), "")
    manifest <- rbind(manifest, data.frame(
      table   = tab$id,
      title   = tab$title,
      sources = paste(tab$sources, collapse = "; "),
      # as.character up front: as.matrix() would otherwise pad the integers to a
      # common width and write " 3" into the CSV.
      n_rows  = as.character(nrow(tab$body)),
      n_cols  = as.character(ncol(tab$body)),
      csv     = file.path("outputs", "tables", paste0(tab$id, ".csv")),
      txt     = file.path("outputs", "tables", paste0(tab$id, ".txt")),
      stringsAsFactors = FALSE))
  }

  tb_write_lines(all_lines, file.path(tdir, "all_tables.txt"))
  mrows <- apply(rbind(names(manifest), as.matrix(manifest)), 1L,
                 function(r) paste(tb_csv_field(r), collapse = ","))
  tb_write_lines(unname(mrows), file.path(tdir, "tables_manifest.csv"))

  tb_log("wrote outputs/tables/all_tables.txt and tables_manifest.csv")
  tb_log("02_tables.R complete: %d tables, %d files in outputs/tables/",
         length(tables), 2L * length(tables) + 2L)
  invisible(tables)
}

if (!interactive()) main()
