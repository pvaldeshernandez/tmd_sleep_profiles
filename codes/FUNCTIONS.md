# FUNCTIONS.md — code registry for the Sleep_Phenotypes reproduction repo

Every callable in `codes/`, as a **tree**: file → function → nested helper. Consult this before
writing new code; reuse or generalize what is here rather than adding a second copy. Update it
whenever a function is added, removed, or its signature changes.

The names marked **[contract]** are the ones `codes/00_run_all.R` verifies in its preflight
(`SP_CONTRACT_FUNCTIONS` / `SP_CONTRACT_CONSTANTS`). A library that does not define all of them
aborts the run with exit code 6 before any step starts. Keep the two lists in step.

Run everything through the master runner:

```
module load R/4.5
Rscript codes/00_run_all.R
```

---

## Load order

```
00_lib.R                         ← what all three steps glob for (codes/00_*.R)
 ├── lib_io.R                    logging, CSV round trip, significance stars
 ├── lib_data.R                  paths, constants, profile derivation
 └── lib_stats.R                 the statistical engine
```

`lib_stats.R` uses constants from `lib_data.R` as lazily-evaluated default arguments and calls
`sp_stars()` from `lib_io.R`, so this is dependency order, not merely alphabetical order.

---

## `00_lib.R` — the umbrella

Sources the three modules with `source(local = TRUE)` so they land in whichever environment the
umbrella is evaluated in — `globalenv()` under a step script, the runner's private contract
environment under `sys.source()`.

- `.sp_lib_dir` — resolved module directory (`$SP_REPRO_ROOT/codes`, else the `--file=` directory,
  else the working directory). Not a function; a `local({...})` value.
- `.sp_lib_modules` — `c("lib_io.R", "lib_data.R", "lib_stats.R")`, in load order.

## `lib_io.R` — the I/O layer

- `sp_log(fmt, ...)` **[contract]** — one timestamped progress line on stdout (never stderr, so the
  runner's `tee` transcript preserves ordering). `sprintf` only when arguments follow, so a literal
  `%` in a message cannot abort a run.
- `sp_stars(p, alpha = 0.05)` **[contract]** — `***` p < 0.001, `**` p < 0.01, `*` p < alpha, `""`
  otherwise; vectorized and NA-safe. The single significance rule, shared by both ANOVA batteries
  and Figure 3.
- `sp_write(x, paths, name, digits = NULL, subdir = NULL, quiet = FALSE)` **[contract]** — the
  canonical CSV writer. No row names, no timestamp inside the file (two runs must be byte-identical),
  optional rounding. **Every output goes through it.**
- `sp_read_output(paths, name, subdir = NULL)` **[contract]** — the canonical reader; exact round
  trip with `sp_write()` (`check.names = FALSE` keeps the correlation matrix's label columns intact).
  Argument names are part of the contract: `02_tables.R` inspects the formals before calling.

## `lib_data.R` — the data layer

The only file that knows the data path or a column name.

- `sp_cols(x)` **[contract]** — column-name side of a `col -> label` constant; passes a bare vector
  through.
- `sp_labels(x)` **[contract]** — named vector mapping column → display label.
- `sp_script_dir()` — directory of the executing script (`--file=`, else a caller's `ofile`), else `NA`.
- `sp_paths(root = Sys.getenv("SP_REPRO_ROOT"))` **[contract]** — `list(root, codes, data, outputs,
  figures)`; creates `outputs/` and `figures/`. `data/` is deliberately not created: its absence is a
  reportable condition.
- `sp_data_file(paths, pattern = "\\.xlsx$")` **[contract]** — the single input workbook.
  `$SP_DATA_FILE` overrides discovery. 0 matches → the copy-the-file instruction; >1 → the candidates.
- `sp_load_raw(path = sp_data_file(), quiet = FALSE)` **[contract]** — **the only reader of `data/`.**
  Returns a base `data.frame`. Codes sex via `SP_SEX_LEVELS` after asserting the raw codes really are
  {1, 2}, and group via `SP_GROUP_LEVELS`.
- `sp_require_cols(df, vars, what)` **[contract]** — `TRUE`, or an error naming every missing column.
- `sp_complete(df, vars)` **[contract]** — listwise-complete subset on a named variable set. The one
  completeness rule; `sp_complete(prof$df, SP_ANALYSIS_VARS)` is what makes N = 79 / df = 1, 73.
- `sp_pca(df, vars, scale = TRUE)` **[contract]** — `list(pca, eigenvalues, pct_var, cum_pct,
  n_retained, scores, loadings)`, Kaiser retention.
- `sp_ward_cut(scores, k, method = "ward.D2")` **[contract]** — `list(hc, cluster)`. `ward.D2` on
  Euclidean distances *is* Ward's method on squared distances; `ward.D` would be a different criterion.
- `sp_derive_profiles(raw, component_cols, severity_col, k = 3, min_cluster_n = 4, labels, seed,
  linkage, quiet)` **[contract]** — **the single canonical profile derivation.** Complete cases →
  z-scored PCA → Kaiser → Ward cut at `k` → drop clusters of `min_cluster_n` **or fewer** (inclusive)
  → order survivors by mean severity. Returns `list(df, df_all, retained, cluster, pca, hc, n_pc,
  sizes, dropped, profile_map, var_exp, k, linkage, distance, min_cluster_n, component_cols,
  severity_col, seed)`.
  - `as_profile(ids)` — inner closure; maps raw cluster ids to the ordered profile factor.

Constants **[contract]**: `SP_SEED`, `SP_PA_ITER`, `SP_PA_QUANTILE`, `SP_ALPHA`,
`SP_PSQI_COMPONENTS`, `SP_PSQI_TOTAL`, `SP_SCL_SUBSCALES`, `SP_SCL_ZERO_INFLATED`,
`SP_BVS_SUBSCALES`, `SP_BVS_TOTAL`, `SP_PANAS_PA`, `SP_PANAS_NA`, `SP_STAI`, `SP_GSI`,
`SP_OUTCOMES_11`, `SP_OUTCOMES_10`, `SP_COMPOSITES`, `SP_COMPOSITES_RESID`, `SP_AGE`, `SP_SEX`,
`SP_SEX_LEVELS`, `SP_GROUP`, `SP_GROUP_LEVELS`, `SP_PROFILE`, `SP_PROFILE_RAW`,
`SP_PROFILE_LABELS`, `SP_PPT_SITES`, `SP_ANALYSIS_VARS`.

> Sex is coded 1/2 and **1 = FEMALE** (fixed by Table 1: the TMD group is 75% female).
> Transform selection is **not** in this file — see `lib_stats.R`.

## `lib_stats.R` — the statistical engine

Reads nothing, writes nothing. `sp_ancova()` and `sp_mancova()` are the **only** places the
`contrasts` option is set (`contr.sum`/`contr.poly`, restored via `on.exit()`).

**Section 0 — descriptives and contingency**
- `sp_describe_group(df, group_col, numeric_vars, count_vars, group_levels, total_label = "Total")`
  **[contract]** — Table 1 in one call. Continuous variables are summarized over their own
  non-missing values (`_n`, `_missing`); categorical counts are percentages of the **group size**.
  - `describe_one(keep)` — inner closure; one row for one logical row-index.
- `sp_chisq(df, row_variable, col_variable, correct = FALSE)` **[contract]** — Pearson chi-square
  with Cramér's V. `correct = FALSE` inverts R's default (Yates on 2×2 is a *different* test). The
  count column is `n_obs`, not `N`, so the figure step's case-insensitive `^n$` cell-count resolver
  cannot pick up the sample size.
- `sp_invariance(df, variable, retained)` **[contract]** — does a variable still vary once part of
  the sample is removed? One computation behind both the C4 exclusion rationale and the zero-variance
  skip in the ANOVA battery.

**Section 1 — correlation structure**
- `sp_corr_summary(R)` **[contract]** — `n_vars`, `mean_abs_r`, `median_abs_r`, `min_r`, `max_r`
  (means on |r|, range signed, exactly as the Results quote them).
- `sp_block_range(R, rows, cols = NULL)` **[contract]** — within- or between-block correlation range;
  drops the unit diagonal when a block meets itself.
- `sp_kmo(R)` **[contract]** — long `data.frame(scope, n_vars, MSA)`: an `overall` row plus one per
  variable.

**Section 2 — dimensionality**
- `sp_parallel(X, n_iter = SP_PA_ITER, probs = SP_PA_QUANTILE, seed = SP_SEED, fm = "ml")`
  **[contract]** — Horn's parallel analysis. Computes the **true** percentile from the first *p*
  columns of `pa$values`; psych's `$pc.sim` is a MEAN and is exposed only as `Random_mean`. Forces
  `mc.cores = 1` so `set.seed()` governs every iteration (`fa.parallel()` otherwise forks with
  `mclapply()` and is not reproducible).
- `sp_efa1(X, fm = "ml", anchor = NULL, seed = SP_SEED)` **[contract]** — one-factor ML EFA with an
  externally held-out anchor. Returns `loadings` (sorted by **signed** loading), `scores`, `var_pct`,
  `r_anchor`, `n_obs`, `n_vars`.
- `sp_residualize(y, on)` **[contract]** — length- and NA-preserving residuals of `y` on `on`.

**Section 3 — response scale**
- `sp_transforms()` **[contract]** — `none` / `log(x + 0.5)` / `sqrt(x - min(x) + 1)`, each as
  `list(label, origin, f, inv)`. Transform and inverse ship together so a figure's back-transform
  cannot drift from the transform the model was fitted on. The square-root `inv` refuses to run
  without its `origin` rather than returning a plausible number on the wrong scale.
- `sp_pick_transform(df, dv, factors, covariates, candidates = sp_transforms())` **[contract]** —
  chooses the scale maximizing the Shapiro–Wilk W **of the residuals of the analysis model**, fitted
  through `sp_ancova()` so the selection cannot be made on a different model than the one reported.
  Returns `dv`, `transform`, `origin`, `W_none`, `W_log`, `W_sqrt`, `W_best`.

**Section 4 — the single Type III / sum-to-zero modelling path**
- `.sp_check_names(vars, what)` — model variables must be syntactically valid R names.
- `.sp_rhs(factors, covariates)` — the shared right-hand side: covariates additive, factors crossed.
- `.sp_terms(factors)` — ANOVA row names for the design effects, in reporting order.
- `sp_ancova(df, dv, factors, covariates, type = 3)` **[contract]** — `list(model, anova)`. **The**
  Type III / sum-to-zero path. Asserts the design factors really are factors.
- `sp_effects(anova_tab, terms, labels)` **[contract]** — `term, F, df1, df2, p, eta2p`; the one
  partial-η² implementation in the repo.
- `sp_ancova_battery(df, dvs, labels, factors, covariates, alpha, transform_map, residualize_on,
  effect_labels)` **[contract]** — one wide row per outcome. Called exactly twice (Table S1, Table 2),
  so their residual df cannot diverge. Order per outcome: transform → residualize → fit → extract.
- `sp_mancova(df, dvs, factors, covariates, type = 3)` **[contract]** — Pillai's trace for every
  effect, covariates included. `car::Manova(type = 3)` under `contr.sum`, matching the univariate
  follow-ups; the Type III intercept row is dropped. Term order is therefore irrelevant.
  - `.sp_pillai(H, E, df_h, df_e, p)` — internal; Pillai's trace from a pair of SSP matrices and its
    standard F approximation, so no printed table is ever parsed.
- `sp_adjusted_means(fit, factors, inv = NULL, counts = NULL)` **[contract]** — emmeans cell means,
  optionally back-transformed. `counts` is a data frame **carrying the factor columns** (the analysis
  frame), not a `table()`.
  - `key(d)` — inner closure; the factor-level join key.
- `sp_simple_effects(fit, of, within, n_tests)` **[contract]** — `revpairwise` (later minus earlier)
  with `adjust = "none"`, so Bonferroni is applied once, here, as `p * n_tests` capped at 1.
- `sp_adjusted_values(fit, factors)` **[contract]** — fitted cell mean at the covariate means plus
  each participant's residual: the Figure 6 point cloud, guaranteed centred on the plotted means.
  - `key(d)` — inner closure, as above.

**Section 5 — one-way ANOVA battery**
- `.sp_group_desc(df, dv, group_col)` — per-group M/SD/n for one variable.
- `sp_oneway_anova(df, dv, group_col)` **[contract]** — one-way ANOVA with η²; returns `NULL` when
  the variable has no variance (a substantive result here, not an error).
- `sp_anova_battery(df, dvs, labels, group_col, alpha)` **[contract]** — one row per variable plus
  `sig`, `alpha`, `skipped`, `n_tested`, `n_significant`. An invariant variable appears as skipped
  rather than vanishing from the table.

---

## Steps

### `01_analysis.R` — every statistic, one CSV per result (27 files)
Contains no statistics of its own: it chooses variables, states the sample, and writes results.
- `fmt_p(p)` — progress-line p value with a leading zero; `< 0.001` below precision.

Local names it fixes: `PROFILE`, `FACTORS`, `COVARIATES`, `K_CLUSTERS`, `MIN_CLUSTER_N`,
`N_SIMPLE_EFFECTS`, the `sp_cols()`-converted `OUTCOMES_11` / `OUTCOMES_10` / `COMPOSITES` / `GSI` /
`STAI` / `PANAS_PA` / `PANAS_NA`, and `OUTCOME_LABELS`.

> **Two columns per composite domain, and the paper uses both.** `<domain>_scaled` (transform only)
> feeds the multivariate omnibus, which the Results report on the domains *as measured*;
> `<domain>_model` (transform + residualization where it applies) feeds Table 2's univariate
> follow-ups. `07_mancova4_multivariate.csv` carries both omnibus runs, flagged by `reported`.

### `02_tables.R` — the five publication tables (pure formatter, 12 files)
Reads only `outputs/`; opens no data and fits no model. Helpers are all presentation-only:
`tb_repo_root`, `tb_paths`, `tb_log`, `tb_warn`, `tb_read`, `tb_fmt`, `tb_p`, `tb_pct`, `tb_star`,
`tb_alpha_str`, `tb_word`, `tb_cap`, `tb_ordinal`, `tb_norm`, `tb_col`, `tb_get`, `tb_scalar`,
`tb_const`, `tb_effect_col`, `tb_effect_values`, `tb_find`, `tb_csv_field`, `tb_write_lines`,
`tb_write_csv`, `tb_pad`, `tb_render_text`, `tb_emit`, `tb_group_column`, `build_table1`,
`build_effect_table`, `tb_note_table2`, `tb_note_tableS1`, `build_tableS2`, `build_tableS3`, `main`.

`build_tableS2()` hard-fails if the 95th-percentile and mean random-eigenvalue columns are identical
— the fingerprint of psych's mean having been written under a percentile heading.

### `03_figures.R` — the six manuscript figures (plot only)
Every annotated number is read from `outputs/`. Figures 1, 3 and 6 additionally rebuild the
participant frame in memory for their point clouds; nothing participant-level is ever written out.
- helpers: `fig_script_dir`, `fig_norm`, `fig_col`, `fig_as_logical`, `fig_int_vector`, `fig_read`,
  `fig_display_profile`, `fig_display_group`, `fig_profile_col`, `fig_group_col`, `fig_psqi_var`,
  `fig_short_outcome`, `fig_p_text`, `fig_df_text`, `fig_as_percent`, `fig_profiles`,
  `fig_cluster_groups`, `fig_cluster_sizes`, `sp_theme`, `fig_legend_at`, `fig_profile_colours`,
  `sp_save_figure`, `fig_loadings_wide`, `fig_composition_stats`, `fig_composition_counts`,
  `fig_simple_effects`, `fig_gsi_column`, `fig_check_interaction`
- panels: `panel_scree`, `panel_dendrogram`, `panel_biplot` (one implementation, called twice)
- figures: `fig1_pca`, `fig2_composition`, `fig3_psqi`, `fig4_correlation`, `fig5_parallel`,
  `fig6_gsi`
- build layer: `build_fig1` … `build_fig6`, `FIG_BUILDERS`, `fig_main(which_figs = 1:6)`

### `00_run_all.R` — the runner
Inert unless it is the script R was invoked with. **The guard is load-bearing:** this file matches
the `codes/00_*.R` glob the steps use, so without it every step would source the runner and start a
nested run.
- `say`, `die`, `fmt_size`, `fmt_secs`, `parse_args` (→ inner `take(flag, cur)`), `snapshot`,
  `status_of`, `run_step`, `pkg_version`
