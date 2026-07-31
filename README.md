# Sleep-Severity Phenotypes in TMD — reproduction repo

This repository reproduces **every number, table and figure** that appears in the
manuscript *"Sleep-severity phenotypes and psychological distress in
temporomandibular disorder"* and in its Supplemental Material — and nothing else.

Running it end to end regenerates:

| Manuscript object | Where it lands |
|---|---|
| Table 1 (sample characteristics) | `outputs/tables/Table1.csv`, `.txt` |
| Table 2 (composite-domain MANCOVA) | `outputs/tables/Table2.csv`, `.txt` |
| Tables S1, S2, S3 (Supplemental Material) | `outputs/tables/TableS1…S3.csv`, `.txt` |
| Figures 1–6 | `figures/Fig1_PCA.png` … `Fig6_GSI_interaction.png` |
| Every statistic quoted in Results, Methods and the figure captions | 27 CSVs in `outputs/` |

Analyses that were **removed from the paper by decision** are deliberately absent:
the cluster-validity battery (silhouette, gap statistic, bootstrap stability,
cross-method comparison), continuous PSQI moderation, sex-stratified models, and
supplementary Figures S1–S4. This repo is the paper, not the project.

---

## The data are not here, and cannot be shared

**The input spreadsheet is restricted human-subjects data. It is not in this
repository, it is not committed, and it cannot be redistributed.** `data/` is
gitignored in its entirety.

To run the pipeline you must place the dataset in `data/` yourself:

```
cp /path/to/Master_Merged_By_ID_short.xlsx  data/
```

Two consequences are enforced by the code rather than left to discipline:

- `data/` is read by exactly one function, `sp_load_raw()`, and by nothing else.
- **No participant-level value is ever written to `outputs/`.** Every file the
  pipeline produces is aggregate — statistics, matrices, counts, loadings. The
  figures draw participant-level points, but those points are rebuilt in memory
  from `data/` at draw time and are never serialized.

If `data/` is empty the run stops immediately with an actionable message (exit
code 2) rather than failing later inside `read_excel()`.

---

## Run it

```
module load R/4.5                                  # 1. environment
cp /path/to/Master_Merged_By_ID_short.xlsx data/   # 2. the data (see above)
Rscript codes/00_run_all.R                         # 3. everything
```

The runner works from any working directory: it resolves the repo root from its
own path. In a **non-interactive** shell `module` may not be defined yet; prefix
with `source /etc/profile.d/modules.sh`.

### Runner options

```
Rscript codes/00_run_all.R --help

  --only 01,03      run only these numbered steps
  --data PATH       use this spreadsheet instead of discovering one in data/
  --clean           delete everything in outputs/ and figures/ before running
                    (data/ is never touched)
  --no-lib-check    skip the library-contract preflight
```

Exit codes: `0` success · `1` a step failed · `2` no spreadsheet in `data/` ·
`3` more than one spreadsheet · `4` no working `Rscript` · `5` missing R
package · `6` the shared libraries do not satisfy the contract the steps are
written against.

Each step runs in **its own R process**, so no option (`contrasts`, `mc.cores`),
attached package, or random-number state can leak from one step into the next.
Everything printed is `tee`'d to `outputs/run_<UTC>.log`, whose header records the
host, the R and package versions, the resolved data path and **the md5 of the
spreadsheet** — so a silent change of input is provable from the log alone.

Individual steps can also be run directly, in order:

```
Rscript codes/01_analysis.R
Rscript codes/02_tables.R
Rscript codes/03_figures.R          # or: Rscript codes/03_figures.R 3 6
```

---

## Layout

```
repro/
├── codes/     all scripts (the only thing under version control that matters)
│   ├── 00_run_all.R    the master runner: preflight, the three steps, the manifest
│   ├── 00_lib.R        umbrella — sources the three library modules, in order
│   ├── lib_io.R        logging, the canonical CSV writer/reader, significance stars
│   ├── lib_data.R      paths, constants, the PSQI → PCA → Ward profile derivation
│   ├── lib_stats.R     the statistical engine (Type III / sum-to-zero, everywhere)
│   ├── 01_analysis.R   step 1 — every statistic          → outputs/*.csv
│   ├── 02_tables.R     step 2 — formatting only          → outputs/tables/*
│   ├── 03_figures.R    step 3 — plotting only            → figures/*.png
│   └── FUNCTIONS.md    the function registry (a tree: file → function)
├── data/      the input spreadsheet — GITIGNORED, never committed, never copied out
├── outputs/   CSV and text results, plus outputs/tables/ and the run log
├── figures/   PNG figures
├── README.md
├── LICENSE
└── .gitignore
```

`outputs/` and `figures/` are gitignored as well: they are *generated*, and
regenerating them from `codes/` + `data/` is the point of the repo. The runner
creates both if they are missing.

### Pipeline

```
codes/00_lib.R ................... umbrella: sources lib_io.R, lib_data.R, lib_stats.R
    │
data/*.xlsx
    │
    ├─ codes/00_run_all.R ......... preflight, runs the steps, writes the manifest
    │
    ├─ codes/01_analysis.R ........ every statistic  ──▶ outputs/*.csv        (27 files)
    ├─ codes/02_tables.R .......... formatting only  ──▶ outputs/tables/*     (12 files)
    └─ codes/03_figures.R ......... plotting only    ──▶ figures/*.png        (6 files)
```

The dependency is strictly one-way: `01 → 02`, `01 → 03`. `02_tables.R` reads
`outputs/` and computes **nothing** — it is a formatter, and it never opens
`data/`. `03_figures.R` reads every number it prints from `outputs/`; it rebuilds
the participant frame in memory only for the point clouds of Figures 1, 3 and 6,
and re-fits the GSI model only to obtain covariate-adjusted points — every *F*,
*t*, *p* and η²p it annotates comes from a CSV.

That is what makes Table S2 and the Figure 5 caption structurally unable to
disagree: the parallel analysis runs **once**, seeded, in `01_analysis.R`, and
both read the same file.

---

## Outputs, and the manuscript item each one carries

### `outputs/` — written by `codes/01_analysis.R`

| File | Manuscript / Supplement item |
|---|---|
| `01_sample_cascade.csv` | Participants: the cascade 84 → 80 → 79, with the reason at each step |
| `01_table1_sample_characteristics.csv` | **Table 1** (source form; age n = 31/83, sex on all 84) |
| `01_sex_by_group_chisq.csv` | Methods/Results: sex × TMD status, N = 84 — uncorrected **and** Yates-corrected, because the manuscript and the working notes disagree about which was reported |
| `02_pca_eigenvalues.csv` | Results Stage 1a: seven PSQI eigenvalues, % variance, Kaiser retention → **Figure 1A** |
| `02_pca_loadings.csv` | Results Stage 1a: component interpretation → **Figures 1C, 1D** |
| `02_cluster_solution.csv` | Results Stage 1b: k = 3, Ward D2 on Euclidean distance, cluster sizes, which cluster was excluded → **Figure 1B** |
| `02_profile_summary.csv` | Results Stage 1b: profile n, diagnostic split, PSQI total M (SD) |
| `02_c4_invariance.csv` | Results/Methods: why the 4-member cluster was excluded, and why PSQI C4 cannot be tested afterwards (one computation, not two claims) |
| `03_psqi_anovas.csv` | Results Stage 1c: one-way ANOVAs on the 7 components + total, Bonferroni α = 0.05/8 → **Figure 3** |
| `04_profile_composition_chisq.csv` | Results Stage 2: χ²(1) = 9.35, *p* = 0.002, *V* = 0.34, N = 80, with the cell counts → **Figure 2** |
| `05_outcome_set.csv` | Methods Stage 3a: the full candidate manifest, including the three zero-inflated SCL-90-R subscales that never entered any analysis |
| `05_correlation_matrix_11.csv` | **Figure 4** (11 outcomes, N = 80) |
| `05_correlation_summary.csv` | Results Stage 3a: mean \|r\|, median \|r\|, signed range |
| `05_correlation_blocks.csv` | Results Stage 3a: the SCL-90-R block range and each block-vs-block range |
| `05_stai_exclusion.csv` | Results Stage 3a: the evidence for dropping STAI-Trait (all ten correlations, plus its distribution) |
| `06_mancova10_multivariate.csv` | Results Stage 3a: ten-outcome MANCOVA, Pillai |
| `06_tableS1_univariate.csv` | **Table S1** (source form; N = 79, df = 1, 73) |
| `06_kmo.csv` | Results Stage 3a: KMO overall and per variable |
| `06_tableS2_parallel.csv` | **Table S2** and **Figure 5** — one seeded run, read by both |
| `06_tableS3_loadings.csv` | **Table S3** (one-factor ML loadings, descending signed) |
| `06_efa_summary.csv` | Results Stage 3a and the notes under Tables S2/S3: dimensions retained, first-component % variance, ML-factor % variance, r(factor score, GSI), and the parallel-analysis settings |
| `07_composite_domains.csv` | Methods Stage 3b: the selected transform per domain (with its Shapiro–Wilk W) and which domains were residualized on what |
| `07_mancova4_multivariate.csv` | Results Stage 3b: four-domain MANCOVA, Pillai. **Two row sets.** The manuscript's omnibus is the one on the domains *as measured* (`model = "as measured"`, `reported = TRUE`); the residualized version that Table 2's univariate follow-ups decompose is written beside it, flagged `reported = FALSE` |
| `07_table2_univariate.csv` | **Table 2** (source form) and the *F*/η²p annotations of **Figure 6** |
| `08_gsi_adjusted_means.csv` | Results Stage 3b: GSI cell means adjusted for age and sex, back-transformed → **Figure 6** points and bars |
| `08_gsi_simple_effects.csv` | Results Stage 3b: the four planned contrasts and their Bonferroni *p* → **Figure 6** brackets |
| `09_ppt_by_profile.csv` | Discussion/limitations: pressure-pain thresholds by profile (the only analysis on a different frame — profiled N = 80, per-site n) |
| `run_<UTC>.log` | Provenance, not a result: full transcript, environment, and the md5 of the input |

### `outputs/tables/` — written by `codes/02_tables.R`

Publication-formatted, from the CSVs above. No statistic is computed here.

| File | Item |
|---|---|
| `Table1.csv` / `.txt` | Table 1, transposed to the published orientation |
| `Table2.csv` / `.txt` | Table 2 |
| `TableS1.csv` / `.txt` | Table S1 |
| `TableS2.csv` / `.txt` | Table S2 |
| `TableS3.csv` / `.txt` | Table S3 |
| `all_tables.txt` | All five, aligned, for pasting into a document |
| `tables_manifest.csv` | Which source CSV produced which table |

### `figures/` — written by `codes/03_figures.R`

| File | Figure | Reads from `outputs/` | Rebuilds the frame? |
|---|---|---|---|
| `Fig1_PCA.png` | Fig 1: scree, dendrogram, two biplots | `02_pca_eigenvalues`, `02_pca_loadings`, `02_cluster_solution` | yes (scores, dendrogram) |
| `Fig2_composition.png` | Fig 2: diagnostic composition of the profiles | `04_profile_composition_chisq` | no — pure plot |
| `Fig3_PSQI_components.png` | Fig 3: PSQI components by profile | `03_psqi_anovas` | yes (violins) |
| `Fig4_correlation_matrix.png` | Fig 4: 11-outcome correlation matrix | `05_correlation_matrix_11` | no — pure plot |
| `Fig5_parallel_scree.png` | Fig 5: parallel analysis | `06_tableS2_parallel` | no — pure plot |
| `Fig6_GSI_interaction.png` | Fig 6: adjusted GSI by profile × TMD | `07_table2_univariate`, `07_composite_domains`, `08_gsi_adjusted_means`, `08_gsi_simple_effects` | yes (adjusted points) |

---

## Function reference

Every callable in the repo, by file. Internal helpers are prefixed `.`; figure-
and table-side helpers (`fig_*`, `tb_*`) are presentation only and contain no
statistics.

### `codes/lib_data.R` — the data layer

The only file in the repo that knows the data path or a column name. Sourcing it
has no side effect other than defining objects (`sp_paths()` does create
`outputs/` and `figures/`).

| Function | Arguments | Returns |
|---|---|---|
| `sp_cols` | `x` | Column names of a `col -> label` constant; passes a bare character vector through |
| `sp_labels` | `x` | Named vector mapping column → display label |
| `sp_script_dir` | — | Directory of the executing script (`--file=` or a caller's `ofile`), else `NA` |
| `sp_paths` | `root = Sys.getenv("SP_REPRO_ROOT")` | `list(root, codes, data, outputs, figures)`; creates `outputs/` and `figures/` |
| `sp_data_file` | `paths = sp_paths()`, `pattern = "\\.xlsx$"` | Absolute path of the single input workbook; errors with the copy-the-file instruction on 0 matches, lists candidates on >1. `$SP_DATA_FILE` overrides discovery |
| `sp_load_raw` | `path = sp_data_file()`, `quiet = FALSE` | The raw `data.frame`. **The only reader of `data/`.** Coerces sex to a factor via `SP_SEX_LEVELS` (asserting the codes really are {1,2}) and group to `SP_GROUP_LEVELS` |
| `sp_require_cols` | `df`, `vars`, `what` | `TRUE`, or an error naming every missing column |
| `sp_complete` | `df`, `vars` | Listwise-complete subset on a named variable set — the one completeness rule |
| `sp_pca` | `df`, `vars`, `scale = TRUE` | `list(pca, eigenvalues, pct_var, cum_pct, n_retained, scores, loadings)`, Kaiser retention |
| `sp_ward_cut` | `scores`, `k`, `method = "ward.D2"` | `list(hc, cluster)` — hierarchical cut of any score matrix |
| `sp_derive_profiles` | `raw`, `component_cols`, `severity_col`, `k = 3`, `min_cluster_n = 4`, `labels`, `seed`, `linkage`, `quiet` | **The single canonical profile derivation.** `list(df, df_all, retained, cluster, pca, hc, n_pc, sizes, dropped, profile_map, var_exp, …)`. `min_cluster_n` is an *inclusive* drop threshold |

> **No transforms here.** `sp_transforms()` / `sp_pick_transform()` live in
> `lib_stats.R` and nowhere else. An earlier draft carried a second, differently
> signed pair in this file; because `lib_stats.R` sorts later it was dead code
> that still looked authoritative, so it was deleted. The surviving pair carries
> the data-dependent `origin` explicitly (`f(x, origin)`, `inv(y, origin)`) and
> records it in `07_composite_domains.csv`, so a back-transform can be rebuilt
> from the CSV alone.

### `codes/lib_stats.R` — the statistical engine

Reads nothing, writes nothing. **`sp_ancova()` and `sp_mancova()` are the only
places the `contrasts` option is set** (`contr.sum`/`contr.poly`, restored via
`on.exit()`): Type III sums of squares are only interpretable under sum-to-zero
coding, and treatment contrasts would silently turn every main effect into a
simple effect at the other factor's reference level.

| Function | Arguments | Returns |
|---|---|---|
| `sp_corr_summary` | `R` | `data.frame(n_vars, mean_abs_r, median_abs_r, min_r, max_r)` — means on \|r\|, range signed |
| `sp_block_range` | `R`, `rows`, `cols = NULL` | `data.frame(min_r, max_r, n_pairs)`; drops the unit diagonal when a block meets itself |
| `sp_kmo` | `R` | Long `data.frame(scope, n_vars, MSA)`: an `overall` row plus one row per variable |
| `sp_parallel` | `X`, `n_iter`, `probs`, `seed`, `fm = "ml"` | `data.frame(Component, Observed, Random_q95, Random_mean, Pct_variance, Retained)`. Computes the **true** percentile from `pa$values` and forces `mc.cores = 1` so the seed governs every iteration |
| `sp_efa1` | `X`, `fm = "ml"`, `anchor = NULL`, `seed` | `list(loadings, scores, var_pct, r_anchor, n_obs, n_vars)`; the anchor must be held *out* of `X` |
| `sp_residualize` | `y`, `on` | Length- and NA-preserving residuals of `y` on `on` |
| `sp_transforms` | — | `none` / `log(x+0.5)` / `sqrt(x-min+1)`, each as `list(label, origin, f, inv)` — transform and inverse ship together |
| `sp_pick_transform` | `df`, `dv`, `factors`, `covariates`, `candidates` | `data.frame(dv, transform, origin, W_none, W_log, W_sqrt, W_best)`; selects on the residuals of the *analysis* model, fitted through `sp_ancova()` |
| `.sp_check_names` | `vars`, `what` | Guard: model variables must be syntactically valid R names |
| `.sp_rhs` | `factors`, `covariates` | The shared right-hand side: covariates additive, factors crossed |
| `.sp_terms` | `factors` | ANOVA row names for the design effects, in reporting order |
| `sp_ancova` | `df`, `dv`, `factors`, `covariates`, `type = 3` | `list(model, anova)` — **the single Type III / sum-to-zero path** |
| `sp_effects` | `anova_tab`, `terms`, `labels` | `data.frame(term, F, df1, df2, p, eta2p)`; one partial-η² implementation for the repo |
| `sp_ancova_battery` | `df`, `dvs`, `labels`, `factors`, `covariates`, `alpha`, `transform_map`, `residualize_on`, `effect_labels` | One wide row per outcome: `n`, `df1`, `df2`, `F_/p_/eta2p_/sig_` per effect, `alpha`, `transform`, `tested_as`, `residualized_on`. Called exactly twice (Table S1, Table 2), so their residual df cannot diverge |
| `sp_mancova` | `df`, `dvs`, `factors`, `covariates`, `type = 3` | `data.frame(effect, Pillai, approx_F, num_df, den_df, p, n)`; `car::Manova(type = 3)` under `contr.sum`, matching the univariate follow-ups |
| `sp_adjusted_means` | `fit`, `factors`, `inv = NULL`, `counts = NULL` | `data.frame(<factors>, n, emmean, SE, df, value, lo, hi)`; `inv` back-transforms to the response scale |
| `sp_simple_effects` | `fit`, `of`, `within`, `n_tests` | `data.frame(of, within, contrast, at, estimate, SE, df, t_ratio, p, p_bonferroni, n_tests)`; `revpairwise`, `adjust = "none"` so Bonferroni is applied once |
| `sp_adjusted_values` | `fit`, `factors` | Named numeric: fitted cell mean at the covariate means + residual — the Figure 6 point cloud, guaranteed centred on the plotted means |
| `.sp_group_desc` | `df`, `dv`, `group_col` | Per-group M/SD/n for one variable |
| `sp_oneway_anova` | `df`, `dv`, `group_col` | One-way ANOVA with η², or `NULL` when the variable has no variance |
| `sp_anova_battery` | `df`, `dvs`, `labels`, `group_col`, `alpha` | One row per variable plus `sig`, `alpha`, `skipped`, `n_tested`, `n_significant`; an invariant variable appears as skipped rather than vanishing |

### `codes/00_lib.R` — the umbrella

All three steps load the shared libraries by globbing `codes/00_*.R`
(`03_figures.R` falls back to `codes/lib_*.R` if that glob is empty). This file
is what makes that glob resolve to the whole library: it sources `lib_io.R`,
`lib_data.R` and `lib_stats.R` — in dependency order — with `source(local =
TRUE)`, so the modules land in whichever environment the umbrella is itself being
evaluated in. That matters because the runner's preflight loads the libraries
with `sys.source()` into a private environment to check the contract; a bare
`source()` would put them in `globalenv()` instead and the check would pass on
the wrong environment. It defines `.sp_lib_dir` and `.sp_lib_modules` and nothing
else.

### `codes/lib_io.R` — the I/O layer

The names below are part of the library **contract** and are verified by the
runner's preflight before any step starts (exit code 6 lists whatever is
absent). `sp_write()`/`sp_read_output()` are an exact round trip, and
`sp_stars()` is called — never re-defined — so a star on a figure and a star in
a table cannot come to mean different things.

| Function | Arguments | Returns |
|---|---|---|
| `sp_write` | `x`, `paths`, `name`, `digits = NULL` | Canonical CSV writer: optional rounding, no row names, UTF-8, logs `wrote outputs/<name>`. **Every output goes through it** |
| `sp_read_output` | `paths`, `name` | Canonical reader for the table and figure steps; missing file → an error naming the step that writes it |
| `sp_log` | `fmt`, `...` | Timestamped progress line on stdout, captured by the run log |
| `sp_stars` | `p`, `alpha` | Significance marker, shared by the ANOVA batteries **and** Figure 3, so table and figure agree by construction |

### Descriptives and contingency — `codes/lib_stats.R`, section 0

| Function | Arguments | Returns |
|---|---|---|
| `sp_describe_group` | `df`, `group_col`, `numeric_vars`, `count_vars`, `group_levels`, `total_label` | Tidy descriptive table by group with explicit `_n` / `_missing` columns — **Table 1 is one call.** A continuous variable is summarized over its own non-missing values (hence age *n* = 31 / *N* = 83); a categorical count is a percentage of the **group size** (hence 24 of 32 TMD = 75.0%) |
| `sp_chisq` | `df`, `row_variable`, `col_variable`, `correct = FALSE` | `data.frame(row_variable, col_variable, n_obs, chi2, df, p, cramers_V, correct, min_expected)`; called twice for sex × TMD and once for profile × TMD. `correct = FALSE` **inverts R's default**: `chisq.test()` applies Yates's correction to 2×2 tables unless told not to, and that is a different test. The count column is `n_obs`, not `N`, because the figure step resolves a cell-count column with a case-insensitive `^n$` |
| `sp_invariance` | `df`, `variable`, `retained` | Does a variable still vary once part of the sample is removed? `retained` is a logical index over the rows, so the function applies to any exclusion rule. Drives both the C4 exclusion rationale and the zero-variance skip in the ANOVA battery — one rule, not two |

Analysis-parameter constants live with the other constants in `lib_data.R`:
`SP_PA_ITER` (1,000), `SP_PA_QUANTILE` (0.95) and `SP_ALPHA` — the per-family
Bonferroni thresholds `psqi` = 0.05/8, `outcomes10` = 0.05/10,
`composites` = 0.05/4. `SP_PALETTE` is optional and is not defined.

### `codes/00_run_all.R` — the runner

Inert unless it is the script R was invoked with. **The guard is load-bearing:**
this file matches the `codes/00_*.R` glob the steps use to load their libraries,
so without it every step would source the runner and start a nested run.

| Function | Arguments | Returns |
|---|---|---|
| `say` | `x = ""`, `...` | Writes one line (or vector) to the terminal *and* to the run log; `sprintf` only when arguments follow |
| `die` | `status`, `...` | Reports and exits with a specific code |
| `fmt_size` | `bytes` | Human-readable file size |
| `fmt_secs` | `s` | Human-readable duration |
| `parse_args` | `argv` | Options list; accepts `--flag value` and `--flag=value` |
| `snapshot` | — | `data.frame(path, size, mtime)` over `outputs/` and `figures/`, for the new/updated/unchanged manifest |
| `status_of` | `p`, `size`, `mtime` | `"new"` / `"updated"` / `"unchanged"` (exact comparison — `all.equal()`'s relative tolerance on an epoch timestamp is a ~27 s window) |
| `run_step` | `script` | Exit status. Runs the step in its own R process, streaming to the terminal and appending to the log via `tee` with `pipefail` |
| `pkg_version` | `p` | Installed version, or `NA` |

### `codes/01_analysis.R` — every statistic

Chooses variables, states the frame each result is computed on, and writes the
result out. It contains no statistics of its own: every model, test and summary
is a library call, which is what makes each number traceable to one function.

| Function | Arguments | Returns |
|---|---|---|
| `fmt_p` | `p` | *p* for a progress line: `"< 0.001"` below the printing precision, three decimals otherwise |

### `codes/02_tables.R` — formatting only

Reads `outputs/`, writes `outputs/tables/`. Opens neither `data/` nor any model.
Column lookups go through normalized-name resolvers so an upstream rename
degrades to a logged note instead of a broken run.

| Function | Arguments | Returns |
|---|---|---|
| `tb_repo_root` | — | Repo root from `$SP_REPRO_ROOT`, the script path, or the cwd |
| `tb_paths` | — | The library's `sp_paths()` when available, else the same list built directly |
| `tb_log` / `tb_warn` | `fmt`, `...` | Progress / warning line |
| `tb_read` | `paths`, `name` | One `outputs/` CSV via `sp_read_output()` when present, else `read.csv` with the same contract |
| `tb_fmt` | `x`, `digits` | Fixed decimals, always with the leading zero |
| `tb_p` | `p`, `digits = 3` | *p*, reported as `< 0.001` rather than rounded to `0.000` |
| `tb_pct` | `x`, `digits = 1` | Percentage string |
| `tb_star` | `p`, `alpha` | A single Bonferroni star (survives the family-wise α carried in the CSV) |
| `tb_alpha_str` | `a` | α for prose: `0.0125`, never `1.25e-02` |
| `tb_word` | `n` | Number as an English word up to twelve |
| `tb_cap` | `s` | Capitalize the first character |
| `tb_ordinal` | `n` | `1st`, `2nd`, `95th` |
| `tb_norm` | `x` | Normalized matching key (lower case, punctuation runs → `_`) |
| `tb_col` | `df`, `patterns`, `what`, `required` | Resolve one column from priority-ordered regexes; ambiguity is an error, not a coin flip |
| `tb_get` | `df`, `patterns`, `what`, `required` | The resolved column's vector, or `NULL` |
| `tb_scalar` | `dfs`, `patterns`, `what`, `required` | One quantity that may live in any of several loaded tables |
| `tb_const` | `df`, `patterns`, `what`, `required` | A value that must be constant down a column (α, n, df1, df2) |
| `tb_effect_col` / `tb_effect_values` | `df`, `effect`, `stat` | Effect × statistic column name / values, tolerant of either word order |
| `tb_find` | `paths`, `exact`, `pattern`, `what` | Locate a source CSV by contract name, then by distinctive pattern |
| `tb_csv_field` | `x` | One quoted CSV field |
| `tb_write_lines` | `lines`, `path` | UTF-8 write, locale-independent |
| `tb_write_csv` | `tab`, `path` | CSV written by hand so published headers survive verbatim |
| `tb_pad` | `x`, `width`, `side` | Pad to a *display* width (`formatC` pads by bytes and misaligns multibyte glyphs) |
| `tb_render_text` | `tab`, `width = 100` | The aligned plain-text rendering |
| `tb_emit` | `tab`, `dir` | Writes `<id>.csv` and `<id>.txt`; returns the text lines |
| `tb_group_column` | `df` | The grouping column of the Table 1 source, detected by the row carrying `Total` |
| `build_table1` | `d1`, `source_name` | Table 1, transposed to the published orientation |
| `build_effect_table` | `d`, `id`, `table_no`, `title_stub`, `label_header`, `star_on`, `note_fun`, `source_name` | Table 2 **and** Table S1 from one builder; the title pins `(N = …; df = …)` |
| `tb_note_table2` / `tb_note_tableS1` | `k`, `alpha` | The published notes, with the family size and α filled in |
| `build_tableS2` | `d`, `efa`, `source_name` | Table S2. Refuses a mean printed under a 95th-percentile heading: identical percentile and mean columns are treated as the `fa.parallel` signature and raise an error |
| `build_tableS3` | `d`, `efa`, `source_names` | Table S3. Accepts only *factor*-named variance columns, so the component's 54.1% cannot be printed as the ML factor's share |
| `main` | — | Resolves every source up front, then emits all five tables plus `all_tables.txt` and `tables_manifest.csv` |

### `codes/03_figures.R` — plotting only

Style, not science. Every annotated statistic is read from `outputs/`.

| Function | Arguments | Returns |
|---|---|---|
| `fig_script_dir` | — | Directory of the executing script |
| `fig_norm` | `x` | Matching key: dash glyphs unified, whitespace collapsed, lower case |
| `fig_col` | `df`, `patterns`, `what`, `required` | First column matching a priority-ordered pattern list |
| `fig_as_logical` | `x` | Logical from logical / numeric / `"true"` / `"retained"` |
| `fig_int_vector` | `df`, `patterns` | Integers held either one-per-row or listed in a single cell (`"59, 21, 4"`) |
| `fig_read` | `paths`, `key` | One registered `outputs/` CSV, resolving by stem if the numeric prefix changed |
| `fig_display_profile` / `fig_display_group` | `x` | Display labels (en dash, as in the manuscript) |
| `fig_profile_col` / `fig_group_col` | `df`, `prefer` | The profile / group column of any frame |
| `fig_psqi_var` | `x` | Any spelling of a PSQI variable (raw column, label, bare `"C3"`) → the raw column name |
| `fig_short_outcome` | `x` | Short axis label for an outcome; STAI is matched before the generic "anxiety" |
| `fig_p_text` | `p`, `prefix = "p"` | `p < 0.001` or `p = 0.017`, always with the leading zero |
| `fig_df_text` | `x` | Degrees of freedom, integer where integral |
| `fig_as_percent` | `v` | Accepts a percent column written either as `28.5` or as `0.285` |
| `fig_profiles` | `paths` | The participant frame, rebuilt once per run via `sp_derive_profiles()` and cached |
| `fig_cluster_groups` | `prof`, `cuts` | Cluster ids, display labels and colours for Figure 1 |
| `fig_cluster_sizes` | `cluster_df`, `cuts` | Observed sizes, **verified against `02_cluster_solution.csv`** — a mismatch is an error, not a relabelled figure |
| `sp_theme` | `base_size = 13`, `style` | One theme for all six figures (`"panel"` adds Figure 1's embellishments) |
| `fig_legend_at` | `pos`, `justification` | Legend placement, bridging the ggplot2 3.5 `legend.position.inside` change |
| `fig_profile_colours` | `variant` | The published blue/gold pair (`"okabe"` or `"poster"`) |
| `sp_save_figure` | `p`, `paths`, `name`, `width`, `height`, `dpi = 300` | Writes the PNG at the published size and logs it |
| `panel_scree` | `eig_df`, `base_size` | Figure 1A |
| `panel_dendrogram` | `hc`, `leaf_cluster`, `colours`, `labels`, `base_size` | Figure 1B |
| `panel_biplot` | `scores`, `loadings`, `groups`, `px`, `py`, `var_pct`, `colours`, `title`, `nudge`, `legend_pos`, `base_size` | One implementation, called twice for Figures 1C and 1D |
| `fig_loadings_wide` | `load_df`, `npc = 3`, `scale = 2` | Loadings as a wide frame in component order, scaled as published |
| `fig1_pca` … `fig6_gsi` | data + statistics as arguments | The six figure builders — no globals |
| `fig_composition_stats` / `fig_composition_counts` | `df` | Figure 2's test statistics (uncorrected) and its cell counts, in whichever shape the analysis wrote them |
| `fig_simple_effects` | `simple_df` | Figure 6's brackets. **Errors** if the source has no Bonferroni-adjusted *p*, rather than printing an unadjusted *p* under a `pB` label |
| `fig_gsi_column` | `d` | The GSI column of the analysis frame |
| `fig_check_interaction` | `fit`, `paths`, `profile_col` | Warns if Figure 6's re-fit disagrees with `07_table2_univariate.csv` |
| `build_fig1` … `build_fig6` | `paths` | Assemble one figure from `outputs/` (+ the rebuilt frame where needed) |
| `fig_main` | `which_figs = 1:6` | Builds and saves the selected figures |

---

## Software environment

| | |
|---|---|
| Platform | HiPerGator (Linux), `module load R/4.5` |
| R | 4.5.3 (2026-03-11) — the manuscript states 4.5.2; no result depends on the patch level |
| Required packages | readxl 1.5.0 · psych 2.6.5 · car 3.1.5 · emmeans 2.0.3 · ggplot2 4.0.3 · patchwork 1.3.2 · ggdendro 0.2.0 · ggrepel 0.9.8 · scales 1.4.0 |
| Also present, not called | cluster · dplyr · tidyr · dendextend |

The runner prints and logs every version it found, and refuses to start
(exit 5) if a required package is missing. In a non-interactive shell,
`module` must be made available first:

```
source /etc/profile.d/modules.sh
module load R/4.5
```

On HiPerGator `Rscript` on `$PATH` is a symlink to a container launcher, so the
runner smoke-tests each candidate interpreter rather than merely checking that
the file exists.

---

## Reproducibility, and the traps that are handled once

- **Determinism.** Every script seeds with `SP_SEED = 2026` at entry. The only
  consumer of the RNG in the analysis is the parallel analysis, which takes and
  re-sets its own seed. Two clean runs produce byte-identical CSVs.
- **Type III everywhere, sum-to-zero contrasts everywhere.** Set in `sp_ancova()`
  / `sp_mancova()` and nowhere else, and restored via `on.exit()`. Under R's
  default treatment contrasts, `car::Anova(type = 3)` returns main effects that
  are simple effects at the other factor's reference level — wrong numbers that
  look plausible. The multivariate omnibus obeys the same rule: `summary.manova()`
  would give sequential (Type I) sums of squares, under which each term is tested
  only against the terms entered before it and formula order silently decides the
  answer, so `sp_mancova()` uses `car::Manova(type = 3)` instead. Confining both
  to one place each is the single most important structural decision here.
- **`psych::fa.parallel` returns the MEAN.** `$pc.sim` is the mean simulated
  eigenvalue even when `quant = 0.95` is requested. `sp_parallel()` computes the
  true percentile from `pa$values` and exposes the mean only under a column
  literally named `Random_mean`; `build_tableS2()` refuses to print a mean under
  a percentile heading. `fa.parallel()` also distributes its iterations with
  `mclapply()`, whose forked children do not inherit a reproducible stream, so
  `mc.cores` is forced to 1 — without which the reference eigenvalues drift
  between runs of identically seeded code.
- **One completeness rule.** `SP_ANALYSIS_VARS` defines N = 79 once. Table S1,
  Table 2, the adjusted means and the simple effects are all built from
  `sp_complete(prof$df, SP_ANALYSIS_VARS)`, which is what makes all four report
  df = 1, 73 (79 observations − 6 parameters). The pressure-pain check is the
  only analysis on a different frame, and records its own per-site n.
- **Sex is coded 1/2 and 1 = FEMALE.** Fixed against Table 1 (the TMD group is
  75% female). `sp_load_raw()` asserts the raw codes are exactly {1, 2} and
  refuses to guess otherwise; reading it the other way inverts every sex-adjusted
  mean in the paper.
- **Two different "% of variance".** The first principal *component* accounts for
  54.1% (parallel analysis, Table S2); the extracted ML *factor* accounts for a
  smaller share (the note under Table S3). Both are written under names that say
  which is which, and the Table S3 builder accepts only factor-named columns.
- **Transform and inverse travel together.** Each candidate scale carries its
  own `f`, `inv` and `origin`, and the origin is recorded in
  `07_composite_domains.csv` — so Figure 6's back-transform is provably the
  inverse of the transform the model was actually fitted on.

---

## Conventions

US English. Fractional numbers keep their leading zero (0.34, never .34). Profile
labels are stored with an ASCII hyphen (`Mild-Moderate`) so CSVs stay plain
ASCII; the en dash used in the manuscript is applied at render time.
