# =============================================================================
# 03_figures.R — the six figures of the manuscript, exactly as published
#
# WHAT THIS SCRIPT DOES
#   Draws Figures 1-6 of the manuscript and nothing else. It is a PLOT-ONLY
#   step: no statistic that appears as text on a figure is computed here.
#   Every annotated number (chi-square, Cramer's V, significance stars, t
#   values, Bonferroni-adjusted p values, eigenvalues, correlations, cluster
#   sizes, percentages of variance) is read from a CSV in outputs/ that an
#   earlier step wrote. That is what keeps a figure from ever disagreeing with
#   the table or the Results sentence that reports the same quantity.
#
#   Figures 2, 4 and 5 are pure plot-from-CSV. Figures 1, 3 and 6 additionally
#   rebuild the participant frame in memory (PSQI -> PCA -> Ward -> drop the
#   4-member cluster) with the canonical sp_derive_profiles(), because a scree
#   plot needs component scores, a violin needs the raw scores behind it and an
#   interaction plot needs its adjusted point cloud. That reconstruction is
#   deterministic and sub-second, and NO reported number originates from it:
#   participant-level values are drawn, never printed, never written out.
#   Figure 6 re-fits the GSI model through the shared sp_ancova() solely to
#   obtain covariate-adjusted individual values; its printed t and p_B come
#   from outputs/, and the re-fit is cross-checked against Table 2.
#
# WHAT IT READS
#   codes/00_*.R                            the shared libraries: constants and
#                                           every canonical function. Globbed and
#                                           sourced in sorted order, the same
#                                           convention 01_analysis.R uses, so
#                                           splitting or renaming a library
#                                           cannot leave this script half-wired.
#   data/<spreadsheet>.xlsx                 only for Figures 1, 3, 6 (see above)
#   outputs/02_pca_eigenvalues.csv          Fig 1A eigenvalues, % and cumulative %
#   outputs/02_pca_loadings.csv             Fig 1C-D loading arrows
#   outputs/02_cluster_solution.csv         Fig 1B cluster sizes (k = 3)
#   outputs/03_psqi_anovas.csv              Fig 3 significance stars and alpha
#   outputs/04_profile_composition_chisq.csv Fig 2 cell counts, chi2, p, V
#   outputs/05_correlation_matrix_11.csv    Fig 4 correlation heat map
#   outputs/06_tableS2_parallel.csv         Fig 5 observed vs random eigenvalues
#   outputs/07_composite_domains.csv        Fig 6 the transform selected for GSI
#   outputs/07_table2_univariate.csv        Fig 6 consistency check (not printed)
#   outputs/08_gsi_adjusted_means.csv       Fig 6 adjusted cell means +- SE
#   outputs/08_gsi_simple_effects.csv       Fig 6 bracket t values and p_B
#
# WHAT IT WRITES
#   figures/Fig1_PCA.png                    2x2: scree | dendrogram | biplots
#   figures/Fig2_composition.png            diagnostic composition of the profiles
#   figures/Fig3_PSQI_components.png        PSQI components by profile (violins)
#   figures/Fig4_correlation_matrix.png     11-outcome correlation matrix
#   figures/Fig5_parallel_scree.png         parallel analysis of the ten outcomes
#   figures/Fig6_GSI_interaction.png        GSI Profile x TMD interaction
#   Nothing else. No CSV, no participant-level file, ever.
#
# HOW TO RUN
#   module load R/4.5
#   Rscript codes/03_figures.R            # all six figures
#   Rscript codes/03_figures.R 3 6        # only Figures 3 and 6
#   Rscript codes/03_figures.R --help
#   Runs from any working directory: the repo root comes from $SP_REPRO_ROOT
#   when the master runner set it, otherwise from this script's own path.
#
# NON-OBVIOUS CHOICES, ALL DELIBERATE
#   * Type III sums of squares with SUM-TO-ZERO contrasts. Figure 6's re-fit
#     goes through sp_ancova(), which is the ONE place contr.sum is set (and
#     restored on exit). Treatment contrasts silently produce different main
#     effects, so the figure would then no longer match Table 2. Never fit a
#     model here with a bare lm().
#   * The psych::fa.parallel quantile trap. fa.parallel returns the MEAN
#     simulated eigenvalue in pc.sim even when a quantile is requested. The
#     Methods declare the 95th percentile. The sp_parallel() call in
#     01_analysis.R therefore writes the true 95th percentile in Random_q95 and
#     psych's mean in the separately named Random_mean column, and
#     Figure 5 plots Random_q95 and nothing else. Because Table S2 and Figure 5
#     read the same column of the same CSV, the caption and the table cannot
#     drift apart the way they did in the submitted version (1.76 vs 1.78).
#   * Gender is coded 1/2 in the spreadsheet and 1 = FEMALE. sp_load_raw()
#     applies that labelling once; this script never touches the raw codes. It
#     matters here only because sex is a covariate in Figure 6's model, where a
#     reversed coding would move every adjusted value.
#   * Two blues and two golds. The published Figure 1 uses the Okabe-Ito pair
#     (#0072B2 / #E69F00) and the published Figures 3 and 6 use the slightly
#     different poster pair (#3B7CB8 / #E0A83B). Both are reproduced verbatim
#     rather than silently unified, because the brief is to reproduce the
#     figures as they appear in the manuscript.
#   * Profile names are rendered with an en dash ("Mild-Moderate" ->
#     "Mild–Moderate") at write time, matching the manuscript text and
#     Figure 1. SP_PROFILE_LABELS keeps the plain-hyphen form for matching.
#   * Numbers printed on figures always carry a leading zero (0.017, not .017)
#     and US English spelling is used throughout.
# =============================================================================


# --- locate the repository and load the canonical library --------------------
# The runner exports SP_REPRO_ROOT; a direct `Rscript codes/03_figures.R` from
# anywhere resolves the root from this file's own path instead.
fig_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", a, value = TRUE)
  if (length(m)) return(dirname(normalizePath(sub("^--file=", "", m[length(m)]))))
  of <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)
  if (!is.null(of)) return(dirname(normalizePath(of)))
  normalizePath(getwd())
}
.sp_root  <- Sys.getenv("SP_REPRO_ROOT", "")
.sp_codes <- if (nzchar(.sp_root)) file.path(.sp_root, "codes") else fig_script_dir()
.sp_libs  <- sort(list.files(.sp_codes, pattern = "^00_.*\\.R$", full.names = TRUE))
if (length(.sp_libs) == 0L)   # libraries not yet carrying the 00_ prefix
  .sp_libs <- sort(list.files(.sp_codes, pattern = "^lib_.*\\.R$", full.names = TRUE))
if (length(.sp_libs) == 0L)
  stop("No shared library (codes/00_*.R) found in ", .sp_codes,
       "\nRun this script from the reproduction repo, or set SP_REPRO_ROOT.")
invisible(lapply(.sp_libs, source))

suppressWarnings(suppressMessages({
  library(ggplot2); library(patchwork); library(ggdendro); library(ggrepel)
  library(scales)
}))

# Under Rscript the default graphics device is a pdf() that writes Rplots.pdf
# into the WORKING DIRECTORY. Assembling Figure 1 needs font metrics before
# ggsave() has opened its own device, which silently drops an Rplots.pdf in the
# repo root -- debris that is not a result and that nothing reads. Pointing the
# default device at pdf(NULL) sends those queries nowhere instead. ggsave() opens
# the png device explicitly, so no figure is affected: this changes where a
# stray device writes, never what is drawn.
options(device = function(...) grDevices::pdf(NULL))

# The library is a contract. Fail once, loudly, naming everything that is
# missing, instead of dying halfway through Figure 4 on an unknown symbol.
local({
  need <- c("sp_paths", "sp_read_output", "sp_log", "sp_load_raw", "sp_data_file",
            "sp_derive_profiles", "sp_complete", "sp_ancova", "sp_adjusted_values",
            "sp_transforms", "sp_cols", "sp_labels",
            "SP_SEED", "SP_PSQI_COMPONENTS", "SP_PSQI_TOTAL", "SP_PROFILE",
            "SP_PROFILE_LABELS", "SP_GROUP", "SP_AGE", "SP_SEX", "SP_GSI",
            "SP_COMPOSITES", "SP_ANALYSIS_VARS")
  miss <- need[!vapply(need, exists, logical(1))]
  if (length(miss))
    stop("the shared libraries do not define: ", paste(miss, collapse = ", "),
         "\n(03_figures.R is written against the library contract in FUNCTIONS.md.)")
})


# =============================================================================
# 1. Figure-side constants — style only. No science lives in this block.
# =============================================================================

# Display form of the profile labels (en dash, as in the manuscript text).
FIG_PROFILE_DISPLAY <- gsub("-", "–", SP_PROFILE_LABELS)
FIG_EXCLUDED_LABEL  <- "Excluded"

# The figure palette. It is a library constant when the library carries one, so
# that tables and figures cannot drift apart on color; the identical values are
# repeated here only as a fallback, because a missing palette must not be the
# reason a figure cannot be drawn.
FIG_PALETTE <- if (exists("SP_PALETTE")) SP_PALETTE else list(
  mild = "#0072B2", severe = "#E69F00", excluded = "#BBBBBB",
  tmd  = "#F5B8B8", control = "#A8DDD0",
  corr_low = "#2166AC", corr_mid = "#F7F7F7", corr_high = "#B2182B")

# Hues that are NOT in SP_PALETTE because they belong to one figure each.
FIG_ACCENT <- list(
  scree_line     = "#3B82C4",   # Fig 1A line and area
  kaiser_rule    = "#C0392B",   # Fig 1A eigenvalue = 1 reference
  excluded_dend  = "#AAAAAA",   # Fig 1B branches of the dropped cluster
  mild_poster    = "#3B7CB8",   # Figs 3 and 6 blue, as published
  severe_poster  = "#E0A83B",   # Figs 3 and 6 gold, as published
  pa_observed    = "#2C6FA6",   # Fig 5 observed eigenvalues
  pa_random      = "#B22222"    # Fig 5 random-data reference
)

# Short panel labels. Keyed by the library's own variable constants so that no
# column name is hardcoded here; SP_PSQI_COMPONENTS is C1..C7 in order, and
# sp_cols() takes the column-name side of a col -> label constant.
stopifnot(length(SP_PSQI_COMPONENTS) == 7L)
FIG_PSQI_SHORT <- c("C1\nSubj. Quality", "C2\nLatency", "C3\nDuration",
                    "C4\nEfficiency", "C5\nDisturbances", "C6\nMedication",
                    "C7\nDaytime")
names(FIG_PSQI_SHORT) <- sp_cols(SP_PSQI_COMPONENTS)
FIG_PSQI_SHORT[SP_PSQI_TOTAL] <- "PSQI\nTotal Score"
# Figure 1's biplot uses the same labels on one line.
FIG_PSQI_INLINE <- sub("\n", "  ", FIG_PSQI_SHORT)

# The outputs each figure consumes. One place to look when a name changes.
FIG_OUTPUT_FILES <- list(
  pca_eigenvalues  = "02_pca_eigenvalues.csv",
  pca_loadings     = "02_pca_loadings.csv",
  cluster_solution = "02_cluster_solution.csv",
  psqi_anovas      = "03_psqi_anovas.csv",
  composition      = "04_profile_composition_chisq.csv",
  corr_matrix      = "05_correlation_matrix_11.csv",
  parallel         = "06_tableS2_parallel.csv",
  composites       = "07_composite_domains.csv",
  table2           = "07_table2_univariate.csv",
  gsi_means        = "08_gsi_adjusted_means.csv",
  gsi_simple       = "08_gsi_simple_effects.csv"
)

FIG_SPECS <- list(
  `1` = list(file = "Fig1_PCA.png",                 width = 22.0, height = 20.0, dpi = 600),
  `2` = list(file = "Fig2_composition.png",         width =  8.0, height =  6.0, dpi = 300),
  `3` = list(file = "Fig3_PSQI_components.png",     width = 12.0, height =  7.0, dpi = 300),
  `4` = list(file = "Fig4_correlation_matrix.png",  width =  7.4, height =  7.4, dpi = 300),
  `5` = list(file = "Fig5_parallel_scree.png",      width =  7.5, height =  5.2, dpi = 300),
  `6` = list(file = "Fig6_GSI_interaction.png",     width =  7.0, height =  5.2, dpi = 300)
)


# =============================================================================
# 2. Small helpers — reading outputs/ and matching labels robustly
# =============================================================================

# Normalize a label for MATCHING only (never for display): unify dash glyphs,
# collapse whitespace, lowercase. Lets "Mild-Moderate", "Mild–Moderate"
# and "mild - moderate" all match the same constant.
fig_norm <- function(x) {
  x <- gsub("[‐-―−]", "-", as.character(x))   # en/em dash, minus
  tolower(trimws(gsub("[[:space:]]+", " ", x)))
}

# First column whose name matches one of `patterns` (most specific first).
fig_col <- function(df, patterns, what = NULL, required = TRUE) {
  for (p in patterns) {
    hit <- names(df)[grepl(p, names(df), ignore.case = TRUE)]
    if (length(hit)) return(hit[1])
  }
  if (required)
    stop("could not find a ", if (is.null(what)) "required" else what,
         " column matching ", paste(patterns, collapse = " / "),
         "\n  columns present: ", paste(names(df), collapse = ", "))
  NA_character_
}

fig_as_logical <- function(x) {
  if (is.logical(x)) return(x)
  if (is.numeric(x)) return(x != 0)
  fig_norm(x) %in% c("true", "t", "yes", "y", "1", "retained")
}

# Integers held either in a numeric column (one row per item) or listed inside
# a single cell such as "59, 21, 4" (repeated down the column, so only the first
# cell is parsed).
fig_int_vector <- function(df, patterns) {
  nm <- fig_col(df, patterns, required = FALSE)
  if (is.na(nm)) return(integer(0))
  v <- df[[nm]]
  if (is.numeric(v)) return(as.integer(v))
  as.integer(unlist(regmatches(as.character(v)[1], gregexpr("[0-9]+", as.character(v)[1]))))
}

# Read one outputs/ CSV through the library's canonical reader. The numeric
# prefix of an output file records which step wrote it; if that prefix ever
# changes, resolve by stem rather than failing on a cosmetic rename.
fig_read <- function(paths, key) {
  name <- FIG_OUTPUT_FILES[[key]]
  if (is.null(name)) stop("no output registered for '", key, "'")
  if (!file.exists(file.path(paths$outputs, name))) {
    stem <- sub("^[0-9]+_", "", name)
    hits <- list.files(paths$outputs, pattern = "\\.csv$")
    hits <- hits[endsWith(hits, stem)]
    if (length(hits) == 1L) {
      name <- hits[1]
    } else if (length(hits) > 1L) {
      stop("several candidates for outputs/", name, ": ", paste(hits, collapse = ", "))
    }
  }
  sp_read_output(paths, name)
}

# Display forms. Anything unrecognized passes through unchanged.
fig_display_profile <- function(x) {
  out <- FIG_PROFILE_DISPLAY[match(fig_norm(x), fig_norm(SP_PROFILE_LABELS))]
  ifelse(is.na(out), as.character(x), out)
}
fig_display_group <- function(x) {
  k <- fig_norm(x)
  ifelse(grepl("^(control|ctrl|hc)", k), "Control",
         ifelse(grepl("tmd|tmj", k), "TMD", as.character(x)))
}

# First column whose values are all profile labels / all diagnostic groups.
fig_profile_col <- function(df, prefer = c(SP_PROFILE, "Profile", "Cluster", "profile")) {
  for (nm in c(intersect(prefer, names(df)), setdiff(names(df), prefer))) {
    v <- unique(df[[nm]][!is.na(df[[nm]])])
    if (length(v) && all(fig_display_profile(v) %in% FIG_PROFILE_DISPLAY)) return(nm)
  }
  NA_character_
}
fig_group_col <- function(df, prefer = c("TMD", "Group", "group", SP_GROUP)) {
  for (nm in c(intersect(prefer, names(df)), setdiff(names(df), prefer))) {
    v <- unique(df[[nm]][!is.na(df[[nm]])])
    if (length(v) && all(fig_display_group(v) %in% c("Control", "TMD"))) return(nm)
  }
  NA_character_
}

# Resolve any spelling of a PSQI variable (raw column, library label, or a bare
# "C3") to the raw column name the library uses.
fig_psqi_var <- function(x) {
  comp <- sp_cols(SP_PSQI_COMPONENTS)
  raw  <- c(comp, SP_PSQI_TOTAL)
  labs <- c(unname(sp_labels(SP_PSQI_COMPONENTS)), "psqi total score")
  vapply(x, function(s) {
    k <- fig_norm(s)
    i <- match(k, fig_norm(raw));  if (!is.na(i)) return(raw[i])
    i <- match(k, fig_norm(labs)); if (!is.na(i)) return(raw[i])
    m <- regmatches(k, regexpr("c[1-7]", k))
    if (length(m) && nzchar(m)) return(comp[as.integer(substr(m, 2, 2))])
    if (grepl("global|total", k)) return(SP_PSQI_TOTAL)
    NA_character_
  }, character(1), USE.NAMES = FALSE)
}

# Short outcome labels for Figure 4, resolved from either the raw column name
# or the library's long label. Order matters: STAI before "anxiety", PANAS and
# BVS before their generic tokens.
fig_short_outcome <- function(x) {
  vapply(x, function(s) {
    k <- fig_norm(s)
    if (grepl("stai", k))                          return("STAI-Trait")
    if (grepl("panas.*pa$|positive affect", k))    return("PANAS-PA")
    if (grepl("panas.*na$|negative affect", k))    return("PANAS-NA")
    if (grepl("aware", k))                         return("BVS-Aware")
    if (grepl("vigil", k))                         return("BVS-Vigil")
    if (grepl("somat", k))                         return("Somatization")
    if (grepl("obsess|_oc$|^oc$", k))              return("Obs-Compuls")
    if (grepl("interpersonal|_is$|^is$", k))       return("Interp Sens")
    if (grepl("depress|_dep$", k))                 return("Depression")
    if (grepl("anxiet|_anx$", k))                  return("Anxiety")
    if (grepl("hostil|_hos$", k))                  return("Hostility")
    as.character(s)
  }, character(1), USE.NAMES = FALSE)
}

# Printed p values always carry a leading zero.
fig_p_text <- function(p, prefix = "p") {
  if (length(p) != 1L || is.na(p)) return(paste0(prefix, " = NA"))
  if (p < 0.001) sprintf("%s < 0.001", prefix) else sprintf("%s = %.3f", prefix, p)
}
fig_df_text <- function(x) {
  if (isTRUE(all.equal(x, round(x)))) sprintf("%d", as.integer(round(x))) else sprintf("%.1f", x)
}

# Percent columns are written either as 28.5 or as 0.285; accept both.
fig_as_percent <- function(v) {
  v <- as.numeric(v)
  if (all(is.na(v))) return(v)
  if (max(v, na.rm = TRUE) <= 1.5) v * 100 else v
}

# The participant frame, rebuilt once per run and shared by Figures 1, 3 and 6.
.fig_cache <- new.env(parent = emptyenv())
fig_profiles <- function(paths) {
  if (is.null(.fig_cache$prof)) {
    .fig_cache$prof <- sp_derive_profiles(sp_load_raw(sp_data_file(paths)))
    sp_log("rebuilt participant frame: %d complete PSQI cases, %d retained profiles",
           nrow(.fig_cache$prof$df_all), nrow(.fig_cache$prof$df))
  }
  .fig_cache$prof
}

# Cluster ids, labels and colors for Figure 1, from the canonical derivation.
fig_cluster_groups <- function(prof, cuts) {
  ids     <- sort(unique(cuts))
  dropped <- as.integer(prof$dropped)
  keep    <- setdiff(ids, dropped)
  stopifnot(length(keep) == 2L)
  map <- prof$profile_map
  if (!is.null(map) && !is.null(names(map)) && all(as.character(keep) %in% names(map))) {
    lab_keep <- fig_display_profile(map[as.character(keep)])
  } else {
    # Fallback with the library's own rule: survivors ordered by mean severity.
    sev <- tapply(prof$df_all[[SP_PSQI_TOTAL]], cuts, mean, na.rm = TRUE)[as.character(keep)]
    lab_keep <- fig_display_profile(SP_PROFILE_LABELS[rank(sev)])
  }
  labels <- setNames(c(lab_keep, rep(FIG_EXCLUDED_LABEL, length(dropped))),
                     as.character(c(keep, dropped)))
  cols   <- setNames(c(FIG_PALETTE$mild, FIG_PALETTE$severe)[match(labels[as.character(keep)],
                                                                 FIG_PROFILE_DISPLAY)],
                     as.character(keep))
  cols[as.character(dropped)] <- FIG_PALETTE$excluded
  list(ids = ids, keep = keep, dropped = dropped, labels = labels, colours = cols)
}

# Cluster sizes are a REPORTED quantity, so they come from outputs/. The
# reconstruction must agree with them; if it does not, the figure would be
# labelled with numbers that no longer describe what it draws.
fig_cluster_sizes <- function(cluster_df, cuts) {
  obs <- table(cuts)
  csv <- fig_int_vector(cluster_df, c("^n$", "^count$", "^cluster_n$", "^sizes?$"))
  if (length(csv) == length(obs)) {
    if (!identical(sort(as.integer(csv)), sort(as.integer(obs))))
      stop("cluster sizes in outputs/", FIG_OUTPUT_FILES$cluster_solution,
           " (", paste(sort(csv), collapse = ", "), ") disagree with the rebuilt ",
           "solution (", paste(sort(as.integer(obs)), collapse = ", "), ")")
  } else {
    sp_log("note: could not read cluster sizes from %s; labelling Fig 1B from the rebuilt cut",
           FIG_OUTPUT_FILES$cluster_solution)
  }
  obs
}


# =============================================================================
# 3. Shared figure style
# =============================================================================

# ONE theme for all six figures. `style = "panel"` adds the multi-panel
# embellishments of Figure 1 (bold axis titles, faint y grid); "plain" is the
# bare theme_classic look of the published Figures 2-6.
sp_theme <- function(base_size = 13, style = c("plain", "panel")) {
  style <- match.arg(style)
  th <- theme_classic(base_size = base_size)
  if (style == "plain") return(th)
  th + theme(
    plot.title         = element_text(face = "bold", size = base_size + 1, hjust = 0),
    axis.title         = element_text(face = "bold"),
    axis.text          = element_text(color = "grey20"),
    legend.title       = element_text(face = "bold"),
    legend.background  = element_rect(fill = "white", color = NA),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.4),
    plot.background    = element_rect(fill = "white", color = NA),
    panel.background   = element_rect(fill = "white", color = NA))
}

# ggplot2 >= 3.5 moved inside-the-panel legends to legend.position.inside;
# passing a numeric legend.position is deprecated. One helper, both worlds.
fig_legend_at <- function(pos, justification = NULL) {
  if (is.null(pos)) return(theme(legend.position = "none"))
  if (is.character(pos)) return(theme(legend.position = pos))
  if (utils::packageVersion("ggplot2") >= "3.5.0") {
    th <- theme(legend.position = "inside", legend.position.inside = pos)
    if (!is.null(justification)) th <- th + theme(legend.justification.inside = justification)
  } else {
    th <- theme(legend.position = pos)
    if (!is.null(justification)) th <- th + theme(legend.justification = justification)
  }
  th
}

# The two blue/gold pairs the manuscript actually uses (see header).
fig_profile_colours <- function(variant = c("okabe", "poster")) {
  variant <- match.arg(variant)
  cols <- if (variant == "okabe") c(FIG_PALETTE$mild, FIG_PALETTE$severe)
          else                    c(FIG_ACCENT$mild_poster, FIG_ACCENT$severe_poster)
  setNames(cols, FIG_PROFILE_DISPLAY)
}

sp_save_figure <- function(p, paths, name, width, height, dpi = 300) {
  path <- file.path(paths$figures, name)
  suppressWarnings(ggsave(path, p, width = width, height = height, dpi = dpi,
                          units = "in", bg = "white"))
  sp_log("wrote figures/%s (%.1f x %.1f in, %d dpi)", name, width, height, dpi)
  invisible(path)
}


# =============================================================================
# 4. Panel builders (Figure 1)
# =============================================================================

# Panel A — scree. `eig_df`: PC (factor), Eigenvalue, CumVar, Retained.
panel_scree <- function(eig_df, base_size = 30) {
  ggplot(eig_df, aes(PC, Eigenvalue, group = 1)) +
    geom_area(fill = FIG_ACCENT$scree_line, alpha = 0.08) +
    geom_line(color = FIG_ACCENT$scree_line, linewidth = 1.5) +
    geom_point(aes(fill = Retained), shape = 21, size = 8, color = "white", stroke = 3) +
    geom_text(aes(label = sprintf("%.1f%%", CumVar)), vjust = -1.3,
              size = base_size * 0.28, fontface = "bold", color = "grey30") +
    scale_fill_manual(values = c(`FALSE` = FIG_PALETTE$excluded, `TRUE` = FIG_ACCENT$scree_line),
                      labels = c("Eigenvalue ≤ 1", "Eigenvalue > 1"), name = NULL) +
    geom_hline(yintercept = 1, linetype = "dashed",
               color = FIG_ACCENT$kaiser_rule, linewidth = 1.2) +
    annotate("text", x = nrow(eig_df) - 0.7, y = 1.18, label = "Kaiser's Rule",
             size = base_size * 0.28, color = FIG_ACCENT$kaiser_rule, hjust = 1) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
    labs(title = "A) Scree Plot", x = "Component", y = "Eigenvalue") +
    sp_theme(base_size, "panel") +
    theme(plot.title = element_text(size = base_size, face = "bold"),
          legend.text = element_text(size = base_size * 0.7),
          legend.key.size = unit(1.2, "cm")) +
    fig_legend_at(c(0.68, 0.78))
}

# Panel B — dendrogram, branches colored by the k-cut.
#   `leaf_cluster` is the cluster id of each LEAF, in dendrogram order;
#   `colours` and `labels` are named by cluster id.
panel_dendrogram <- function(hc, leaf_cluster, colours, labels, base_size = 30) {
  seg <- ggdendro::segment(ggdendro::dendro_data(hc, type = "rectangle"))
  leaf_col <- colours[as.character(leaf_cluster)]
  # A branch takes the color of the cluster owning most of the leaves under it.
  seg$col <- vapply(seq_len(nrow(seg)), function(i) {
    rg  <- range(c(seg$x[i], seg$xend[i]))
    idx <- which(seq_along(leaf_cluster) >= rg[1] & seq_along(leaf_cluster) <= rg[2])
    if (!length(idx)) return("grey60")
    names(which.max(table(leaf_col[idx])))
  }, character(1))
  ids <- unique(leaf_cluster)
  rect_df <- do.call(rbind, lapply(ids, function(k) {
    pos <- which(leaf_cluster == k)
    data.frame(xmin = min(pos) - 0.5, xmax = max(pos) + 0.5,
               col = unname(colours[as.character(k)]))
  }))
  lab_df <- do.call(rbind, lapply(ids, function(k) {
    data.frame(x = mean(which(leaf_cluster == k)), y = -3.5,
               label = unname(labels[as.character(k)]),
               col = unname(colours[as.character(k)]))
  }))
  ggplot() +
    geom_segment(data = seg, aes(x, y, xend = xend, yend = yend, color = col),
                 linewidth = 0.8, show.legend = FALSE) +
    geom_rect(data = rect_df, aes(xmin = xmin, xmax = xmax, ymin = -2, ymax = 0, color = col),
              fill = NA, linewidth = 1.2, show.legend = FALSE) +
    geom_text(data = lab_df, aes(x, y, label = label, color = col),
              size = base_size * 0.28, show.legend = FALSE) +
    scale_color_identity() +
    scale_y_continuous(expand = expansion(mult = c(0.10, 0.02))) +
    scale_x_continuous(expand = expansion(mult = 0.06)) +
    labs(title = "B) Hierarchical Cluster Dendrogram",
         y = "Ward's Linkage Distance", x = NULL) +
    sp_theme(base_size, "panel") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.title = element_text(size = base_size, face = "bold"))
}

# Panels C and D — correlation biplot with 95% ellipses. ONE implementation,
# called twice; `nudge` only moves crowded variable labels.
panel_biplot <- function(scores, loadings, groups, px, py, var_pct, colours,
                         title, nudge = NULL, legend_pos = NULL, base_size = 30) {
  xn <- paste0("PC", px); yn <- paste0("PC", py)
  sc <- as.data.frame(scores); sc$Group <- groups
  ell <- sc[sc$Group != FIG_EXCLUDED_LABEL, , drop = FALSE]
  lbp <- loadings; lbp$enx <- 0; lbp$eny <- 0
  if (!is.null(nudge)) for (i in seq_len(nrow(nudge))) {
    j <- which(trimws(lbp$label) == trimws(nudge$label[i]))
    if (length(j)) { lbp$enx[j] <- nudge$dx[i]; lbp$eny[j] <- nudge$dy[i] }
  }
  ggplot() +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey82", linewidth = 0.6) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey82", linewidth = 0.6) +
    stat_ellipse(data = ell, aes(.data[[xn]], .data[[yn]], color = Group),
                 level = 0.95, linewidth = 1.5, linetype = "dashed") +
    geom_point(data = sc, aes(.data[[xn]], .data[[yn]], color = Group),
               shape = 21, fill = "white", size = 5, alpha = 0.85, stroke = 2) +
    geom_segment(data = loadings, aes(x = 0, y = 0, xend = .data[[xn]], yend = .data[[yn]]),
                 arrow = arrow(length = unit(0.4, "cm"), type = "closed"),
                 color = "grey15", linewidth = 1.0) +
    geom_text_repel(data = lbp, aes(.data[[xn]], .data[[yn]], label = label),
                    nudge_x = lbp[[xn]] * 0.5 + lbp$enx,
                    nudge_y = lbp[[yn]] * 0.5 + lbp$eny,
                    size = base_size * 0.29, color = "grey10", segment.color = "grey55",
                    segment.size = 0.5, box.padding = 0.6, point.padding = 0.4,
                    max.overlaps = 20, seed = 42) +
    # Two empty layers whose only purpose is the second legend block: a dashed
    # rule for the ellipse and an arrow glyph for the loading vectors.
    geom_line(data = data.frame(x = NA_real_, y = NA_real_, lbl = "95% CI ellipse"),
              aes(x, y, linetype = lbl), color = "grey40", linewidth = 1.2) +
    geom_line(data = data.frame(x = NA_real_, y = NA_real_, lbl = "Variable loadings"),
              aes(x, y, linetype = lbl), color = "grey15", linewidth = 1.2,
              key_glyph = function(data, params, size) {
                grid::segmentsGrob(x0 = unit(0.05, "npc"), y0 = unit(0.5, "npc"),
                                   x1 = unit(0.85, "npc"), y1 = unit(0.5, "npc"),
                                   arrow = arrow(length = unit(0.18, "cm"), type = "closed"),
                                   gp = grid::gpar(col = "grey15", lwd = 2.5))
              }) +
    scale_color_manual(values = colours, name = "Sleep Cluster") +
    scale_linetype_manual(values = c(`95% CI ellipse` = "dashed",
                                     `Variable loadings` = "solid"), name = NULL) +
    labs(title = title,
         x = sprintf("Component %d (%.1f%% variance)", px, var_pct[px]),
         y = sprintf("Component %d (%.1f%% variance)", py, var_pct[py])) +
    sp_theme(base_size, "panel") +
    theme(legend.background = element_rect(fill = scales::alpha("white", 0.7), color = NA),
          legend.text  = element_text(size = base_size * 0.7),
          legend.title = element_text(size = base_size * 0.75, face = "bold"),
          plot.title   = element_text(size = base_size, face = "bold"),
          panel.grid   = element_blank()) +
    fig_legend_at(legend_pos, justification = c(0, 1))
}


# =============================================================================
# 5. The six figures
# =============================================================================

# ---- Figure 1 : PCA and clustering summary (2 x 2) --------------------------
fig1_pca <- function(prof, eig_df, load_df, cluster_df, base_size = 30) {
  k <- if (!is.null(prof$k)) as.integer(prof$k) else length(prof$sizes)
  k_csv <- fig_col(cluster_df, c("^k$", "^n_?clusters$"), required = FALSE)
  if (!is.na(k_csv) && is.numeric(cluster_df[[k_csv]]))
    stopifnot(as.integer(cluster_df[[k_csv]][1]) == k)
  # The cluster id of every participant, straight from the derivation (the same
  # vector the analysis used) rather than a second cut of the tree.
  cuts <- if (!is.null(prof$cluster)) as.integer(prof$cluster) else
    as.integer(stats::cutree(prof$hc, k = k))
  grp   <- fig_cluster_groups(prof, cuts)
  sizes <- fig_cluster_sizes(cluster_df, cuts)

  # --- Panel A: eigenvalues, % and cumulative % all come from the CSV --------
  eig_v  <- as.numeric(eig_df[[fig_col(eig_df, c("^eigen", "^value$"), "eigenvalue")]])
  pct_v  <- fig_as_percent(eig_df[[fig_col(eig_df, c("^pct_?var", "percent", "^prop", "variance"),
                                           "percent-of-variance")]])
  cum_c  <- fig_col(eig_df, c("^cum"), required = FALSE)
  cum_v  <- if (is.na(cum_c)) cumsum(pct_v) else fig_as_percent(eig_df[[cum_c]])
  ret_c  <- fig_col(eig_df, c("^retain", "^kaiser"), required = FALSE)
  ret_v  <- if (is.na(ret_c)) eig_v > 1 else fig_as_logical(eig_df[[ret_c]])
  pc_c   <- fig_col(eig_df, c("^pc$", "^component$", "^comp"), required = FALSE)
  pc_lab <- if (is.na(pc_c)) paste0("PC", seq_along(eig_v)) else {
    v <- eig_df[[pc_c]]
    if (is.numeric(v)) paste0("PC", v) else as.character(v)
  }
  scree <- data.frame(PC = factor(pc_lab, levels = pc_lab), Eigenvalue = eig_v,
                      CumVar = cum_v, Retained = ret_v)
  pA <- panel_scree(scree, base_size)

  # --- Panel B: dendrogram, labelled with the reported cluster sizes ---------
  leaf_cut <- cuts[prof$hc$order]
  labels_n <- setNames(sprintf("%s\n(n=%d)", grp$labels[as.character(grp$ids)],
                               as.integer(sizes[as.character(grp$ids)])),
                       as.character(grp$ids))
  cols_dend <- grp$colours
  cols_dend[as.character(grp$dropped)] <- FIG_ACCENT$excluded_dend  # as published
  pB <- panel_dendrogram(prof$hc, leaf_cut, cols_dend, labels_n, base_size)

  # --- Panels C and D: correlation biplot -----------------------------------
  # sp_pca() returns a list; $scores is the score matrix and the standard
  # deviations are the square roots of its eigenvalues. Dividing the scores by
  # them is what makes this a CORRELATION biplot.
  sc_raw <- prof$pca$scores
  sdev   <- sqrt(prof$pca$eigenvalues)
  stopifnot(ncol(sc_raw) >= 3L)
  scores <- as.data.frame(sweep(sc_raw[, 1:3, drop = FALSE], 2, sdev[1:3], "/"))
  colnames(scores) <- paste0("PC", 1:3)
  groups <- factor(unname(grp$labels[as.character(cuts)]),
                   levels = c(FIG_PROFILE_DISPLAY, FIG_EXCLUDED_LABEL))
  load_w <- fig_loadings_wide(load_df, npc = 3)
  cols_pt <- c(grp$colours[as.character(grp$keep)])
  names(cols_pt) <- grp$labels[as.character(grp$keep)]
  cols_pt[FIG_EXCLUDED_LABEL] <- FIG_PALETTE$excluded
  pC <- panel_biplot(scores, load_w, groups, 1, 2, pct_v, cols_pt,
                     "C) Components 1 and 2", legend_pos = c(0.02, 0.98),
                     base_size = base_size)
  # C3 (Duration) and C4 (Efficiency) overlap in the PC1 x PC3 plane; these are
  # the two label nudges the published panel uses.
  psqi_cols <- sp_cols(SP_PSQI_COMPONENTS)
  pD <- panel_biplot(scores, load_w, groups, 1, 3, pct_v, cols_pt,
                     "D) Components 1 and 3",
                     nudge = data.frame(label = unname(FIG_PSQI_INLINE[psqi_cols[3:4]]),
                                        dx = c(-1.2, 0.0), dy = c(0.0, 1.2)),
                     base_size = base_size)
  (pA | pB) / (pC | pD)
}

# Loadings arrive either wide (variable + PC1..PCn) or long (variable,
# component, loading); return them wide, in the library's component order,
# scaled by 2 for legibility exactly as published.
fig_loadings_wide <- function(load_df, npc = 3, scale = 2.0) {
  pc_cols <- names(load_df)[grepl("^(pc|comp)[._ ]?[0-9]+$", names(load_df), ignore.case = TRUE)]
  var_col <- fig_col(load_df, c("^variable$", "^component$", "^item$", "^psqi", "^dv$", "^name$",
                                "^x$", "^$"), "PSQI variable", required = FALSE)
  if (is.na(var_col)) var_col <- names(load_df)[!names(load_df) %in% pc_cols][1]
  if (length(pc_cols) > 0L && length(pc_cols) < npc)
    stop("Figure 1 draws components 1-", npc, ", but outputs/",
         FIG_OUTPUT_FILES$pca_loadings, " carries loadings for only ",
         length(pc_cols), " (", paste(pc_cols, collapse = ", "), ")")
  if (length(pc_cols) >= npc) {
    ord <- order(as.integer(gsub("\\D", "", pc_cols)))
    pc_cols <- pc_cols[ord][seq_len(npc)]
    out <- data.frame(var = fig_psqi_var(load_df[[var_col]]), stringsAsFactors = FALSE)
    for (i in seq_len(npc)) out[[paste0("PC", i)]] <- as.numeric(load_df[[pc_cols[i]]]) * scale
  } else {
    comp_col <- fig_col(load_df, c("^pc$", "^component$", "^comp$"), "component index")
    load_col <- fig_col(load_df, c("^loading$", "^value$", "^r$"), "loading")
    idx <- as.integer(gsub("\\D", "", as.character(load_df[[comp_col]])))
    out <- data.frame(var = unique(fig_psqi_var(load_df[[var_col]])), stringsAsFactors = FALSE)
    for (i in seq_len(npc)) {
      s <- load_df[idx == i, , drop = FALSE]
      out[[paste0("PC", i)]] <-
        as.numeric(s[[load_col]])[match(out$var, fig_psqi_var(s[[var_col]]))] * scale
    }
  }
  out <- out[match(sp_cols(SP_PSQI_COMPONENTS), out$var), , drop = FALSE]
  if (anyNA(out$var))
    stop("outputs/", FIG_OUTPUT_FILES$pca_loadings,
         " does not contain a loading row for every PSQI component")
  out$label <- unname(FIG_PSQI_INLINE[out$var])
  out
}

# ---- Figure 2 : diagnostic composition of the two profiles ------------------
# Pure plot: counts, chi-square, p and Cramer's V all come from the CSV.
fig2_composition <- function(comp_df, base_size = 15) {
  st  <- fig_composition_stats(comp_df)
  cnt <- fig_composition_counts(comp_df)
  cnt$pct <- with(cnt, ave(n, Profile, FUN = function(z) z / sum(z) * 100))
  cnt$Profile <- factor(cnt$Profile, levels = FIG_PROFILE_DISPLAY)
  # Level order sets the stack: ggplot stacks the last level at the bottom, so
  # Control first puts TMD at the base of the bar, as published.
  cnt$Group <- factor(cnt$Group, levels = c("Control", "TMD"))

  ggplot(cnt, aes(Profile, pct, fill = Group)) +
    geom_col(width = 0.6, color = "white", linewidth = 0.8) +
    geom_text(aes(label = sprintf("%s\n%d (%.0f%%)", Group, n, pct)),
              position = position_stack(vjust = 0.5), fontface = "bold", size = 6) +
    scale_fill_manual(values = c(TMD = FIG_PALETTE$tmd, Control = FIG_PALETTE$control),
                      guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15)),
                       labels = function(x) paste0(x, "%")) +
    annotate("text", x = 1.5, y = 112, hjust = 0.5, size = 6,
             color = "grey20", fontface = "italic",
             label = sprintf("χ²(%s) = %.2f, %s\nCramér's V = %.3f",
                             fig_df_text(st$df), st$chi2, fig_p_text(st$p), st$V)) +
    labs(x = "Sleep-Severity Profile", y = "Percentage of Profile (%)") +
    sp_theme(base_size)
}

fig_composition_stats <- function(df) {
  # The uncorrected test is the one the manuscript reports for the profiles.
  cc <- fig_col(df, c("^correct"), required = FALSE)
  if (!is.na(cc) && any(!fig_as_logical(df[[cc]]))) df <- df[!fig_as_logical(df[[cc]]), , drop = FALSE]
  list(chi2 = as.numeric(df[[fig_col(df, c("^chi2$", "^chisq", "^x2$", "chi"), "chi-square")]][1]),
       df   = as.numeric(df[[fig_col(df, c("^df$", "^df_"), "degrees of freedom")]][1]),
       p    = as.numeric(df[[fig_col(df, c("^p$", "^p_?value"), "p value")]][1]),
       V    = as.numeric(df[[fig_col(df, c("cramer", "^v$"), "Cramer's V")]][1]))
}

# Observed cell counts, in whichever of the three shapes the analysis wrote:
#   (a) fully long   — a profile column, a group column and a count column;
#   (b) one row per profile with a count column per group (n_control, n_TMD)
#       — the shape 01_analysis.R writes;
#   (c) a single row with one column per profile x group cell.
fig_composition_counts <- function(df) {
  gtok <- list(Control = "control|ctrl", TMD = "tmd|tmjd")
  pcol <- fig_profile_col(df)
  gcol <- fig_group_col(df)
  ncol_ <- fig_col(df, c("^n$", "^count$", "^obs", "^freq"), required = FALSE)
  if (!is.na(pcol) && !is.na(gcol) && !is.na(ncol_))
    return(data.frame(Profile = fig_display_profile(df[[pcol]]),
                      Group   = fig_display_group(df[[gcol]]),
                      n       = as.integer(df[[ncol_]]), stringsAsFactors = FALSE))
  if (!is.na(pcol)) {
    # Count columns only: a name must start with n_/count_/obs_ so that a
    # percentage column such as pct_TMD is never mistaken for a count.
    is_num <- vapply(df, is.numeric, logical(1))
    hits <- lapply(gtok, function(rx)
      names(df)[is_num &
                grepl("^(n|count|obs)[_.]", names(df), ignore.case = TRUE) &
                grepl(rx, names(df), ignore.case = TRUE)])
    if (all(lengths(hits) >= 1L))
      return(do.call(rbind, lapply(names(gtok), function(g) data.frame(
        Profile = fig_display_profile(df[[pcol]]), Group = g,
        n = as.integer(df[[hits[[g]][1]]]), stringsAsFactors = FALSE))))
  }
  ptok <- tolower(sub("[-– ].*$", "", SP_PROFILE_LABELS))          # mild / severe
  out <- do.call(rbind, lapply(seq_along(ptok), function(i) {
    do.call(rbind, lapply(names(gtok), function(g) {
      hit <- names(df)[grepl(ptok[i], names(df), ignore.case = TRUE) &
                       grepl(gtok[[g]], names(df), ignore.case = TRUE)]
      if (!length(hit)) return(NULL)
      data.frame(Profile = FIG_PROFILE_DISPLAY[i], Group = g,
                 n = as.integer(df[[hit[1]]][1]), stringsAsFactors = FALSE)
    }))
  }))
  if (is.null(out) || nrow(out) != 2L * length(ptok))
    stop("Figure 2 needs the observed cell counts in outputs/",
         FIG_OUTPUT_FILES$composition,
         "\n  expected either long columns (profile, group, n) or one column per",
         " profile x group cell;\n  columns present: ", paste(names(df), collapse = ", "))
  out
}

# ---- Figure 3 : PSQI components by profile ----------------------------------
# Violins are drawn from the rebuilt frame; every star is read from the ANOVA
# table, so figure and Results cannot disagree about what is significant.
fig3_psqi <- function(df, profile_col, anova_df, base_size = 13) {
  var_col <- fig_col(anova_df, c("^dv$", "^variable$", "^outcome$", "^measure$",
                                 "^component$", "^name$"), "PSQI variable")
  rows <- data.frame(var = fig_psqi_var(anova_df[[var_col]]), stringsAsFactors = FALSE)
  skip_c <- fig_col(anova_df, c("^skipped$", "^zero_?var"), required = FALSE)
  rows$skipped <- if (is.na(skip_c)) FALSE else fig_as_logical(anova_df[[skip_c]])
  f_col  <- fig_col(anova_df, c("^f$", "^f_?value"), required = FALSE)
  if (!is.na(f_col)) rows$skipped <- rows$skipped | is.na(anova_df[[f_col]])
  sig_c  <- fig_col(anova_df, c("^sig$", "^stars?$", "^signif"), required = FALSE)
  p_col  <- fig_col(anova_df, c("^p$", "^p_?value"), "p value")
  a_col  <- fig_col(anova_df, c("^alpha$"), required = FALSE)
  alpha  <- if (is.na(a_col)) SP_ALPHA$psqi else as.numeric(anova_df[[a_col]][1])
  rows$star <- if (!is.na(sig_c)) as.character(anova_df[[sig_c]]) else
    vapply(as.numeric(anova_df[[p_col]]), function(p) sp_stars(p, alpha), character(1))
  rows$star[is.na(rows$star) | !nzchar(rows$star)] <- "ns"

  keep <- !rows$skipped & !is.na(rows$var) & rows$var %in% names(df)
  vars <- rows$var[keep]; stars <- rows$star[keep]
  if (!length(vars)) stop("no plottable PSQI rows in outputs/", FIG_OUTPUT_FILES$psqi_anovas)
  labs <- unname(FIG_PSQI_SHORT[vars])

  long <- do.call(rbind, lapply(seq_along(vars), function(i) data.frame(
    Profile = fig_display_profile(df[[profile_col]]), Panel = labs[i],
    Score = as.numeric(df[[vars[i]]]), stringsAsFactors = FALSE)))
  long$Profile <- factor(long$Profile, levels = FIG_PROFILE_DISPLAY)
  long$Panel   <- factor(long$Panel, levels = labs)
  star_df <- data.frame(Panel = factor(labs, levels = labs), star = stars,
                        Score = vapply(vars, function(v) max(df[[v]], na.rm = TRUE) * 1.05,
                                       numeric(1)), stringsAsFactors = FALSE)
  cols <- fig_profile_colours("poster")

  ggplot(long, aes(Profile, Score, fill = Profile, color = Profile)) +
    geom_violin(alpha = 0.30, linewidth = 0.8, trim = TRUE) +
    geom_jitter(width = 0.12, height = 0, size = 1.7, alpha = 0.75) +
    geom_text(data = star_df, aes(x = 1.5, y = Score, label = star), inherit.aes = FALSE,
              size = 5.5, fontface = "bold", color = "grey25") +
    scale_fill_manual(values = cols, guide = "none") +
    scale_color_manual(values = cols, guide = "none") +
    facet_wrap(~ Panel, nrow = 2, scales = "free_y") +
    labs(x = NULL, y = "Score") +
    sp_theme(base_size) +
    theme(strip.text = element_text(face = "bold", size = 10.5),
          strip.background = element_rect(color = "black", linewidth = 0.5),
          axis.text.x = element_text(size = 12))
}

# ---- Figure 4 : correlation matrix of the eleven outcomes -------------------
# Pure plot: every printed coefficient is a cell of the stored matrix.
fig4_correlation <- function(corr_df, base_size = 13) {
  num <- vapply(corr_df, is.numeric, logical(1))
  lab_col <- names(corr_df)[!num][1]
  if (is.na(lab_col)) stop("outputs/", FIG_OUTPUT_FILES$corr_matrix,
                           " has no column of variable names")
  R <- as.matrix(corr_df[, num, drop = FALSE])
  labs <- fig_short_outcome(corr_df[[lab_col]])
  if (nrow(R) != ncol(R))
    stop("outputs/", FIG_OUTPUT_FILES$corr_matrix, " is not square (",
         nrow(R), " x ", ncol(R), ")")
  dimnames(R) <- list(labs, labs)

  p <- ncol(R)
  gd <- do.call(rbind, lapply(seq_len(p), function(a) do.call(rbind, lapply(seq_len(a), function(b)
    data.frame(row = factor(labs[a], levels = rev(labs)),   # rows top to bottom
               col = factor(labs[b], levels = labs),        # columns left to right
               r   = R[a, b], stringsAsFactors = FALSE)))))
  gd$txtcol <- ifelse(abs(gd$r) > 0.6, "white", "black")

  ggplot(gd, aes(col, row, fill = r)) +
    geom_tile(color = "grey85", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.2f", r), color = txtcol), size = 4) +
    scale_color_identity() +
    scale_fill_gradient2(low = FIG_PALETTE$corr_low, mid = FIG_PALETTE$corr_mid,
                         high = FIG_PALETTE$corr_high, midpoint = 0, limits = c(-1, 1),
                         breaks = c(-1, 0, 1), name = NULL) +
    scale_x_discrete(position = "bottom") +
    coord_fixed() +
    labs(x = NULL, y = NULL) +
    sp_theme(base_size) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          legend.direction = "vertical",
          legend.key.height = unit(1.7, "cm"), legend.key.width = unit(0.5, "cm"),
          plot.margin = margin(2, 2, 2, 2)) +
    # Color bar parked over the last (STAI) column, nudged down from the top.
    fig_legend_at(c(0.955, 0.60))
}

# ---- Figure 5 : parallel analysis of the ten outcomes -----------------------
# Pure plot. The dashed reference is Random_q95 — the TRUE 95th percentile
# written by sp_parallel(), never psych's pc.sim mean (see header).
fig5_parallel <- function(pa_df, base_size = 13) {
  obs <- as.numeric(pa_df[[fig_col(pa_df, c("^observed$", "^obs"), "observed eigenvalue")]])
  rnd <- as.numeric(pa_df[[fig_col(pa_df, c("q95", "95", "quantile", "^random$"),
                                   "95th-percentile random eigenvalue")]])
  pct <- fig_as_percent(pa_df[[fig_col(pa_df, c("^pct", "percent", "var"), "percent of variance")]])
  cmp_c <- fig_col(pa_df, c("^component$", "^factor$", "^comp", "^dim"), required = FALSE)
  cmp <- if (is.na(cmp_c)) seq_along(obs) else {
    v <- pa_df[[cmp_c]]
    if (is.numeric(v)) as.integer(v) else as.integer(gsub("\\D", "", as.character(v)))
  }
  ret_c <- fig_col(pa_df, c("^retained$", "^retain"), required = FALSE)
  ret <- if (is.na(ret_c)) obs > rnd else fig_as_logical(pa_df[[ret_c]])
  sd_ <- data.frame(Factor = cmp, obs = obs, rand = rnd, retained = ret, pct = pct)
  p <- nrow(sd_)

  ggplot(sd_, aes(Factor, obs)) +
    geom_area(fill = FIG_ACCENT$pa_observed, alpha = 0.10) +
    geom_line(color = FIG_ACCENT$pa_observed, linewidth = 1.2) +
    geom_line(aes(y = rand), color = FIG_ACCENT$pa_random, linewidth = 1.0, linetype = "dashed") +
    geom_point(aes(fill = retained), shape = 21, size = 4, stroke = 1.1,
               color = FIG_ACCENT$pa_observed) +
    scale_fill_manual(values = c(`TRUE` = FIG_ACCENT$pa_observed, `FALSE` = "grey75"),
                      labels = c(`TRUE` = "Retained (obs > random)", `FALSE` = "Not retained"),
                      name = NULL) +
    # Eigenvalue and share of variance, nudged above each point and clear of
    # the random-data reference line.
    geom_text(aes(y = obs + 0.32, label = sprintf("%.2f\n(%.0f%%)", obs, pct)),
              size = 3.2, fontface = "bold", color = "grey25", vjust = 0) +
    annotate("text", x = p - 1.5, y = sd_$rand[1] + 0.20, label = "Random data (95th pct)",
             color = FIG_ACCENT$pa_random, size = 3.6, fontface = "italic") +
    scale_x_continuous(breaks = sd_$Factor) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.18))) +
    labs(x = "Factor", y = "Eigenvalue") +
    sp_theme(base_size) +
    fig_legend_at(c(0.75, 0.85))
}

# ---- Figure 6 : GSI Profile x TMD interaction -------------------------------
# `points_df` (Profile, Group, y) is the covariate-adjusted point cloud built
# in build_fig6(); every printed statistic comes from means_df / simple_df.
fig6_gsi <- function(points_df, means_df, simple_df, base_size = 13) {
  pcol <- fig_profile_col(means_df); gcol <- fig_group_col(means_df)
  if (is.na(pcol) || is.na(gcol))
    stop("outputs/", FIG_OUTPUT_FILES$gsi_means, " must carry a profile and a group column")
  val_c <- fig_col(means_df, c("^value$", "^response$", "^gsi$", "^emmean$"), "adjusted mean")
  lo_c  <- fig_col(means_df, c("^lo$", "^lower", "^asymp.lcl", "lcl"), required = FALSE)
  hi_c  <- fig_col(means_df, c("^hi$", "^upper", "^asymp.ucl", "ucl"), required = FALSE)
  emm <- data.frame(Profile = fig_display_profile(means_df[[pcol]]),
                    Group   = fig_display_group(means_df[[gcol]]),
                    value   = as.numeric(means_df[[val_c]]), stringsAsFactors = FALSE)
  emm$lo <- if (is.na(lo_c)) emm$value else as.numeric(means_df[[lo_c]])
  emm$hi <- if (is.na(hi_c)) emm$value else as.numeric(means_df[[hi_c]])

  xpos  <- c(Control = 1, TMD = 2)
  dodge <- 0.10
  emm$xd <- xpos[emm$Group] + ifelse(emm$Profile == FIG_PROFILE_DISPLAY[1], -dodge, dodge)
  emm$Profile <- factor(emm$Profile, levels = FIG_PROFILE_DISPLAY)

  pts <- points_df
  pts$Profile <- factor(fig_display_profile(pts$Profile), levels = FIG_PROFILE_DISPLAY)
  pts$Group   <- fig_display_group(pts$Group)
  # One combined jittered cloud per TMD level, colored by profile (as published).
  set.seed(SP_SEED)
  pts$xd <- xpos[pts$Group] + runif(nrow(pts), -0.16, 0.16)

  se  <- fig_simple_effects(simple_df)
  gv  <- function(pr, gr) emm$value[emm$Profile == pr & emm$Group == gr]
  gx  <- function(pr, gr) emm$xd[emm$Profile == pr & emm$Group == gr]

  # Vertical bracket: profile contrast within a diagnostic group, text rotated
  # to the left of the bracket. Drawn only when it survives Bonferroni.
  vb <- NULL
  for (g in names(xpos)) {
    r <- se[se$kind == "profile_within_group" & se$at == g, , drop = FALSE]
    if (!nrow(r) || is.na(r$p_bonf[1]) || r$p_bonf[1] >= 0.05) next
    cells <- emm$value[emm$Group == g]
    vb <- rbind(vb, data.frame(
      xv = xpos[[g]] - 0.24, xend = xpos[[g]] + dodge,
      ylo = min(cells), yhi = max(cells),
      lab = sprintf("t(%s) = %.2f\n%s", fig_df_text(r$df[1]), r$t[1],
                    fig_p_text(r$p_bonf[1], "p_B"))))
  }
  # Horizontal bracket: TMD contrast within a profile, with a vertical drop at
  # its right (TMD) end down to that cell mean; text above the rule.
  hb <- NULL; hbv <- NULL
  for (pr in FIG_PROFILE_DISPLAY) {
    r <- se[se$kind == "group_within_profile" & se$at == pr, , drop = FALSE]
    if (!nrow(r) || is.na(r$p_bonf[1]) || r$p_bonf[1] >= 0.05) next
    yb <- max(gv(pr, "Control"), gv(pr, "TMD")) + 0.10
    hb <- rbind(hb, data.frame(x1 = gx(pr, "Control"), x2 = gx(pr, "TMD"), y = yb,
                               xm = (gx(pr, "Control") + gx(pr, "TMD")) / 2,
                               lab = sprintf("t(%s) = %.2f, %s", fig_df_text(r$df[1]), r$t[1],
                                             fig_p_text(r$p_bonf[1], "p_B"))))
    hbv <- rbind(hbv, data.frame(x = gx(pr, "TMD"), ytop = yb, ybot = gv(pr, "TMD")))
  }

  cols <- fig_profile_colours("poster")
  p <- ggplot() +
    geom_point(data = pts, aes(xd, y, color = Profile), size = 1.5, alpha = 0.55) +
    geom_line(data = emm, aes(xd, value, color = Profile, group = Profile), linewidth = 1.2) +
    geom_errorbar(data = emm, aes(xd, ymin = lo, ymax = hi, color = Profile),
                  width = 0.07, linewidth = 1.0) +
    geom_point(data = emm, aes(xd, value, color = Profile), size = 5, stroke = 1.6,
               shape = 21, fill = "white")
  if (!is.null(vb)) p <- p +
    geom_segment(data = vb, aes(x = xv, xend = xend, y = ylo, yend = ylo),
                 linetype = "dashed", color = "grey45") +
    geom_segment(data = vb, aes(x = xv, xend = xend, y = yhi, yend = yhi),
                 linetype = "dashed", color = "grey45") +
    geom_segment(data = vb, aes(x = xv, xend = xv, y = ylo, yend = yhi),
                 linetype = "dashed", color = "grey45") +
    geom_text(data = vb, aes(x = xv - 0.06, y = (ylo + yhi) / 2, label = lab),
              angle = 90, size = 3.1, color = "grey30", lineheight = 0.9, hjust = 0.5)
  if (!is.null(hb)) p <- p +
    geom_segment(data = hb, aes(x = x1, xend = x2, y = y, yend = y),
                 linetype = "dashed", color = "grey45") +
    geom_segment(data = hbv, aes(x = x, xend = x, y = ytop, yend = ybot),
                 linetype = "dashed", color = "grey45") +
    geom_text(data = hb, aes(x = xm, y = y + 0.05, label = lab), size = 3.1, color = "grey30")
  p +
    scale_color_manual(values = cols, name = "Sleep-Severity Profile") +
    scale_x_continuous(breaks = unname(xpos), labels = names(xpos), limits = c(0.68, 2.18),
                       expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.10))) +
    labs(x = "TMD Status", y = "Adjusted General Distress (SCL-90-R GSI)") +
    sp_theme(base_size) +
    theme(legend.background = element_rect(fill = scales::alpha("white", 0.7), color = NA),
          plot.margin = margin(2, 4, 2, 2)) +
    fig_legend_at(c(0.72, 0.86))
}

# Classify the simple-effects rows: a contrast is either between profiles
# WITHIN a diagnostic group, or between groups WITHIN a profile. Classification
# is by the value held in the "at" column, so it does not depend on how the
# contrast itself was spelled.
fig_simple_effects <- function(simple_df) {
  t_col  <- fig_col(simple_df, c("^t_?ratio$", "^t$", "^t_?value$"), "t ratio")
  df_col <- fig_col(simple_df, c("^df$", "^df2$"), "degrees of freedom")
  pb_col <- fig_col(simple_df, c("^p_?bonf", "^p_?adj", "^p_?holm"), required = FALSE)
  if (is.na(pb_col))
    stop("outputs/", FIG_OUTPUT_FILES$gsi_simple, " has no Bonferroni-adjusted p column;",
         " Figure 6 labels its brackets p_B and must not print an unadjusted p under that name")
  at_col <- fig_col(simple_df, c("^at$", "^within$", "^by$", "^level$"), required = FALSE)
  at_raw <- if (!is.na(at_col)) as.character(simple_df[[at_col]]) else {
    g <- fig_group_col(simple_df); pcl <- fig_profile_col(simple_df)
    if (is.na(g) && is.na(pcl))
      stop("outputs/", FIG_OUTPUT_FILES$gsi_simple,
           " must say which level each simple effect is taken within")
    v <- rep(NA_character_, nrow(simple_df))
    if (!is.na(g))   v <- ifelse(is.na(v), as.character(simple_df[[g]]), v)
    if (!is.na(pcl)) v <- ifelse(is.na(v), as.character(simple_df[[pcl]]), v)
    v
  }
  disp_g <- fig_display_group(at_raw); disp_p <- fig_display_profile(at_raw)
  kind <- ifelse(disp_g %in% c("Control", "TMD"), "profile_within_group",
                 ifelse(disp_p %in% FIG_PROFILE_DISPLAY, "group_within_profile", NA))
  at   <- ifelse(kind == "profile_within_group", disp_g, disp_p)
  data.frame(kind = kind, at = at, t = as.numeric(simple_df[[t_col]]),
             df = as.numeric(simple_df[[df_col]]),
             p_bonf = as.numeric(simple_df[[pb_col]]), stringsAsFactors = FALSE)
}


# =============================================================================
# 6. Build layer — reads outputs/, calls the pure builders, saves the PNG
# =============================================================================

build_fig1 <- function(paths) {
  fig1_pca(fig_profiles(paths),
           fig_read(paths, "pca_eigenvalues"),
           fig_read(paths, "pca_loadings"),
           fig_read(paths, "cluster_solution"))
}

build_fig2 <- function(paths) fig2_composition(fig_read(paths, "composition"))

build_fig3 <- function(paths) {
  prof <- fig_profiles(paths)
  pcol <- fig_profile_col(prof$df)
  if (is.na(pcol)) stop("the derived frame has no profile column")
  fig3_psqi(prof$df, pcol, fig_read(paths, "psqi_anovas"))
}

build_fig4 <- function(paths) fig4_correlation(fig_read(paths, "corr_matrix"))

build_fig5 <- function(paths) fig5_parallel(fig_read(paths, "parallel"))

build_fig6 <- function(paths) {
  prof  <- fig_profiles(paths)
  pcol  <- fig_profile_col(prof$df)
  if (is.na(pcol)) stop("the derived frame has no profile column")
  # SP_ANALYSIS_VARS is the ONE completeness rule behind N = 79 / df = 1, 73.
  d <- sp_complete(prof$df, SP_ANALYSIS_VARS)

  # The scale the GSI model was fitted on is a recorded decision, not a guess:
  # read it, and use the inverse that ships with it so the back-transform can
  # never disagree with the transform.
  comp   <- fig_read(paths, "composites")
  dv_c   <- fig_col(comp, c("^dv$", "^domain$", "^composite$", "^outcome$", "^variable$"),
                    "composite name")
  tr_c   <- fig_col(comp, c("^transform$", "^transform"), "transform")
  or_c   <- fig_col(comp, c("^origin$"), required = FALSE)
  gsi_ix <- which(grepl("gsi|general distress", fig_norm(comp[[dv_c]])))
  if (!length(gsi_ix))
    stop("outputs/", FIG_OUTPUT_FILES$composites, " has no GSI row")
  tr_name <- as.character(comp[[tr_c]][gsi_ix[1]])
  trs <- sp_transforms()
  if (!tr_name %in% names(trs))
    stop("unknown transform '", tr_name, "' for the GSI; known: ",
         paste(names(trs), collapse = ", "))
  tr <- trs[[tr_name]]
  # Each candidate scale ships with its own inverse AND with the offset that
  # inverse needs (sqrt(x - min + 1) is data-dependent). The offset is recorded
  # in the CSV precisely so the back-transform can be rebuilt from it.
  origin <- if (is.na(or_c)) tr$origin(d[[fig_gsi_column(d)]]) else
    as.numeric(comp[[or_c]][gsi_ix[1]])
  bt <- function(y) tr$inv(y, origin)

  gsi <- fig_gsi_column(d)
  model_col <- paste0(gsi, "_model")     # a syntactically valid name, as in 01_analysis.R
  d[[model_col]] <- tr$f(d[[gsi]], origin)
  # sp_ancova() is the only place sum-to-zero contrasts are set: the figure's
  # model is therefore literally the model behind Table 2.
  factors <- c(pcol, SP_GROUP)
  fit <- sp_ancova(d, dv = model_col, factors = factors, covariates = c(SP_AGE, SP_SEX))
  mod <- if (inherits(fit, "lm")) fit else fit$model
  fig_check_interaction(fit, paths, pcol)

  # Build the cloud from the fitted model's own frame, so the points are aligned
  # with sp_adjusted_values() by construction rather than by a row-order
  # assumption, and are exactly the rows the model used.
  mf <- stats::model.frame(mod)
  points_df <- data.frame(
    Profile = mf[[pcol]], Group = mf[[SP_GROUP]],
    y = bt(sp_adjusted_values(mod, factors = factors)),
    stringsAsFactors = FALSE)
  fig6_gsi(points_df, fig_read(paths, "gsi_means"), fig_read(paths, "gsi_simple"))
}

fig_gsi_column <- function(d) {
  cand <- unique(c(sp_cols(SP_GSI), sp_cols(SP_COMPOSITES)))
  hit  <- cand[cand %in% names(d) & grepl("gsi", fig_norm(cand))]
  if (!length(hit)) stop("no GSI column found in the analysis frame")
  hit[1]
}

# The figure's re-fit must be the model Table 2 reports. Compare, and warn
# rather than stop, so a column-naming difference cannot cost a figure.
fig_check_interaction <- function(fit, paths, profile_col) {
  tryCatch({
    tab <- fig_read(paths, "table2")
    dv_c <- fig_col(tab, c("^dv$", "^domain$", "^composite$", "^outcome$", "^variable$"))
    i <- which(grepl("gsi|general distress", fig_norm(tab[[dv_c]])))[1]
    f_c <- fig_col(tab, c("^f_?inter", "inter.*_f$", "^f_?x$"))
    f_tab <- as.numeric(tab[[f_c]][i])
    at <- if (inherits(fit, "lm")) car::Anova(fit, type = 3) else fit$anova
    term <- paste(profile_col, SP_GROUP, sep = ":")
    f_fit <- as.numeric(at[term, grep("^F", colnames(at))[1]])
    if (is.finite(f_tab) && is.finite(f_fit) && abs(f_tab - f_fit) > 0.05)
      warning(sprintf("Figure 6 re-fit gives interaction F = %.2f but %s reports %.2f",
                      f_fit, FIG_OUTPUT_FILES$table2, f_tab), call. = FALSE)
    else
      sp_log("Fig 6 re-fit matches %s (interaction F = %.2f)", FIG_OUTPUT_FILES$table2, f_fit)
  }, error = function(e)
    sp_log("Fig 6 / Table 2 consistency check skipped (%s)", conditionMessage(e)))
}

FIG_BUILDERS <- list(`1` = build_fig1, `2` = build_fig2, `3` = build_fig3,
                     `4` = build_fig4, `5` = build_fig5, `6` = build_fig6)


# =============================================================================
# 7. Entry point
# =============================================================================

fig_main <- function(which_figs = 1:6) {
  paths <- sp_paths()
  set.seed(SP_SEED)                      # only the Fig 6 jitter consumes the RNG
  sp_log("03_figures.R: building figure(s) %s", paste(which_figs, collapse = ", "))
  for (i in which_figs) {
    key  <- as.character(i)
    spec <- FIG_SPECS[[key]]
    t0   <- Sys.time()
    p    <- FIG_BUILDERS[[key]](paths)
    sp_save_figure(p, paths, spec$file, spec$width, spec$height, spec$dpi)
    sp_log("Figure %s done in %.1f s", key, as.numeric(difftime(Sys.time(), t0, units = "secs")))
  }
  sp_log("03_figures.R: %d figure(s) written to figures/", length(which_figs))
  invisible(TRUE)
}

if (!interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  if (any(args %in% c("-h", "--help"))) {
    cat("Usage: Rscript codes/03_figures.R [N ...]\n",
        "  no arguments  build all six manuscript figures\n",
        "  N ...         build only these figures, e.g. `3 6`\n", sep = "")
  } else {
    sel <- if (!length(args)) 1:6 else suppressWarnings(as.integer(args))
    if (anyNA(sel) || !all(sel %in% 1:6))
      stop("figure numbers must be between 1 and 6; got: ", paste(args, collapse = " "))
    fig_main(sort(unique(sel)))
  }
}
